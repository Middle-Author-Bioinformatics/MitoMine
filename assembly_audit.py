"""Small, retained assembly evidence. No graph or sequence is invented."""
from __future__ import annotations

from collections import Counter
import csv
from pathlib import Path
import re


def sequence_health(sequence):
    sequence = sequence.upper()
    runs = [{'start': match.start()+1, 'end': match.end(), 'length': len(match[0])}
            for match in re.finditer('N+', sequence)]
    return {'length_bp': len(sequence), 'n_bp': sequence.count('N'),
            'n_percent': round(100*sequence.count('N')/len(sequence), 4) if sequence else 0,
            'n_runs': runs, 'longest_n_run_bp': max((r['length'] for r in runs), default=0),
            'other_ambiguous_bp': sum(base not in 'ACGTN' for base in sequence)}


def path_nodes(description):
    """GetOrganelle headers: >1 … path=12+,34-,12+ or >12+,34-,12+ …"""
    match = re.search(r'(?:^|\s)(?:path|nodes?)\s*[=:]\s*([^\s]+)', description, re.I)
    token = match[1] if match else description.split()[0] if description.split() else ''
    token = re.sub(r'\(circular\)$', '', token, flags=re.I)
    token = re.sub(r'^[^,]*?--', '', token)
    # Underscores can be part of a merged node ID (e.g. 12_34+).
    parts = re.split(r'[,;]|(?<=[+-])_', token)
    if not parts or any(not re.fullmatch(r'[A-Za-z0-9_.:]+[+-]', part) for part in parts):
        return []
    return [part[:-1] for part in parts]


def gc_counts(sequence):
    bases = Counter(sequence.upper())
    denominator = sum(bases[base] for base in 'ACGTWS')
    numerator = sum(bases[base] for base in 'CGS')
    return numerator, denominator


def graph_segments(path):
    result = {}
    if path.stat().st_size > 100*1024**2:
        return None
    with path.open(errors='replace') as handle:
        for line in handle:
            fields = line.rstrip().split('\t')
            if len(fields) >= 3 and fields[0] == 'S':
                length = len(fields[2]) if fields[2] != '*' else next(
                    (int(tag[5:]) for tag in fields[3:] if re.fullmatch(r'LN:i:\d+', tag)), None)
                result[fields[1]] = length
    return result


def supporting_files(fasta):
    """Associate graphN exactly; graph1 must not accidentally select graph10."""
    match = re.search(r'graph(\d+)(?!\d)', fasta.name)
    graphs = [path for path in sorted(fasta.parent.glob('*.gfa')) if path.is_file() and not path.is_symlink() and match and
              re.search(r'graph'+match[1]+r'(?!\d)', path.name)]
    graph = next((path for path in graphs if path.name.endswith('.path_sequence.gfa')), graphs[0] if len(graphs) == 1 else None)
    annotations = sorted(path for path in fasta.parent.glob('*.csv') if path.is_file() and not path.is_symlink() and path.stat().st_size <= 10*1024**2)
    return graph, annotations[0] if len(annotations) == 1 else None


def getorganelle_audit(files):
    from Bio import SeqIO
    records, gc_total, gc_denominator = [], 0, 0
    graph_cache = {}
    for path in files:
        graph, annotation = supporting_files(Path(path))
        if graph and graph not in graph_cache:
            try:
                graph_cache[graph] = graph_segments(graph)
            except (OSError,ValueError):
                graph_cache[graph] = None
        lengths = graph_cache.get(graph)
        cox1_nodes = set()
        if annotation:
            with annotation.open(errors='replace') as handle:
                for row in csv.reader(handle, delimiter='\t'):
                    if len(row) >= 3 and set(row[2].lower().split(',')) & {'cox1','coi','co1'}:
                        cox1_nodes.add(row[0].strip())
        for record in SeqIO.parse(path, 'fasta'):
            nodes = path_nodes(record.description)
            gc, denominator = gc_counts(str(record.seq))
            gc_total += gc; gc_denominator += denominator
            missing = sorted(node for node in set(nodes) if node not in lengths) if lengths is not None else None
            unknown_lengths = sorted(node for node in set(nodes) if node in lengths and lengths[node] is None) if lengths is not None else None
            records.append({'file': Path(path).name, 'header': record.description,
                            'length_bp': len(record.seq), 'node_path': nodes,
                            'circular_header': '(circular)' in record.description.lower(),
                            'gc_percent': round(100*gc/denominator, 2) if denominator else None,
                            'gc_denominator_bp': denominator,
                            'graph': graph.name if graph else '', 'missing_graph_nodes': missing,
                            'unknown_length_nodes': unknown_lengths,
                            'unique_node_bp_before_overlaps': sum(lengths[node] for node in set(nodes)) if nodes and lengths is not None and not missing and not unknown_lengths else None,
                            'cox1_annotation': any(edge in cox1_nodes for node in nodes for edge in node.split('_')) if annotation and nodes else None,
                            'repeated_nodes': sorted(node for node, count in Counter(nodes).items() if count > 1)})
    multiple = len(files) > 1
    repeated = any(record['repeated_nodes'] for record in records)
    # A missing node path is unknown, rather than proof of a simple path.
    assessed = bool(records) and all(record['node_path'] for record in records)
    return {'convoluted': True if multiple or repeated else False if assessed else None,
            'failed_result': not bool(records),
            'multiple_final_fastas': multiple, 'final_fasta_count': len(files),
            'record_count': len(records), 'repeated_nodes': repeated,
            'circular_scaffold_count': sum(record['circular_header'] for record in records),
            'unclosed_scaffold_count': sum(not record['circular_header'] for record in records),
            'total_bp': sum(record['length_bp'] for record in records),
            'totals_scope': 'all_final_path_records_including_alternatives',
            'gc_percent': round(100*gc_total/gc_denominator, 2) if gc_denominator else None,
            'paths_assessed': assessed, 'records': records}


def novoplasty_log_summary(path):
    """Summarize native debug counters and final logged contigs, not intermediate reads."""
    markers = Counter()
    ranges, contigs, messages, config = {}, [], [], {}
    current = None
    final = False
    for raw in Path(path).open(errors='replace'):
        line = raw.strip()
        setting = re.fullmatch(r'(Project name|Genome [Rr]ange|K-mer|Read Length|Insert size)\s*=\s*(.*)', line)
        if setting:
            config[setting[1].lower().replace(' ','_')] = setting[2]
        counter = re.fullmatch(r'(\d+(?:\.\d+)?)\s+(POSITION|POSITION_BACK|READ_LENGTH|READ_COUNT|READ_EX|EXTENSIONS|AVERAGE_COVERAGE)',line)
        if counter:
            value, key = float(counter[1]), counter[2]
            entry = ranges.setdefault(key, {'min':value,'max':value,'observations':0})
            entry['min'] = min(entry['min'],value); entry['max'] = max(entry['max'],value); entry['observations'] += 1
        if re.fullmatch(r'OPTION\d+',line):
            markers['option'] += 1
        for key in ['stop NOBACK','stop NOFORWARD','CORRECTED READ','DELETE READS AND SEED']:
            if line.endswith(key):
                markers[key] += 1
        if re.match(r'-*Assembly \d+ finished:',line):
            final = True; messages.append(line.strip('-')[:300])
            current = None
        if final and re.match(r'>Contig\S+',line):
            current = {'header':line[1:], 'length_bp':0,'n_bp':0,'other_ambiguous_bp':0}
            contigs.append(current)
        elif current and re.fullmatch(r'[ACGTRYSWKMBDHVNX]+',line, re.I):
            nt = line.upper(); current['length_bp'] += len(nt); current['n_bp'] += nt.count('N')
            current['other_ambiguous_bp'] += sum(base not in 'ACGTN' for base in nt)
        elif line:
            current = None
    return {'config':config,'native_counters':ranges,'markers':dict(markers),
            'completion_messages':messages[-10:], 'logged_final_contigs':contigs,
            'logged_final_contig_count':len(contigs)}


def log_excerpt(path, maximum=70):
    """Bounded native lines, not inferred biological conclusions."""
    selected = []
    pattern = re.compile(r'circular|contig|assembl|coverage|ambigu|gap|seed|extend|warning|error|overlap|hetero', re.I)
    with Path(path).open(errors='replace') as handle:
        for line in handle:
            if pattern.search(line):
                selected.append(line.strip()[:500])
                if len(selected) >= maximum:
                    break
    return selected


def recovery_log_files(folder, method):
    """Include NOVOPlasty's Log_*.txt and Extended log*.txt, never read FASTQs."""
    paths = []
    for path in sorted(Path(folder).rglob('*')):
        if path.is_file() and not path.is_symlink() and path.suffix.lower() in {'.log', '.txt', '.err'}:
            if method == 'novoplasty' and re.search(r'log|extend', path.name, re.I):
                paths.append(path)
    return paths


def selection_reason(summary):
    if summary.get('recovery_selection') == 'first_circular':
        return 'First circular assembly recovered.'
    if summary.get('recovery_selection') == 'best_linear':
        return ('Longest linear candidate; gene recovery breaks ties.' if summary.get('linear_ranking') == 'length'
                else 'Most expected genes recovered; length breaks ties.')
    return 'Selected by the saved acceptance policy.'

