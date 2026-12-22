"""Retain ITS variants, aligned cassettes and substitution-only IUPAC summaries.

These are sequence groups, not a count of phased biological haplotypes. The
original full-length records and their source/graph provenance remain untouched.
"""
from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path

from report_evidence import fasta_records


def pair_alignment(left, right):
    if left == right:
        return left, right, 1.0, 1.0
    from Bio.Align import PairwiseAligner
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-3,
                              open_gap_score=-6, extend_gap_score=-.5)
    alignment = aligner.align(left, right)[0]
    a, b = [], []
    coords = alignment.coordinates
    for i in range(coords.shape[1]-1):
        x, y = coords[:, i]; xx, yy = coords[:, i+1]
        size = max(xx-x, yy-y)
        a.append(left[x:xx] if xx > x else '-'*size)
        b.append(right[y:yy] if yy > y else '-'*size)
    a, b = ''.join(a), ''.join(b)
    aligned = sum(x != '-' and y != '-' for x, y in zip(a, b))
    identical = sum(x == y and x in 'ACGT' for x, y in zip(a, b))
    return a, b, identical/max(len(a), 1), aligned/max(len(left), len(right), 1)


def star_alignment(records):
    reference_id = sorted(records, key=lambda key: (-len(records[key]), key))[0]
    reference = records[reference_id]
    mapped, widths = {}, defaultdict(int)
    for name, sequence in records.items():
        left, right, identity, coverage = pair_alignment(reference, sequence)
        bases, insertions, position = [], defaultdict(str), 0
        for a, b in zip(left, right):
            if a == '-':
                insertions[position] += b
            else:
                bases.append(b); position += 1
        for position, insertion in insertions.items():
            widths[position] = max(widths[position], len(insertion))
        mapped[name] = bases, insertions
    output = {}
    for name, (bases, insertions) in mapped.items():
        output[name] = ''.join(insertions.get(i, '').ljust(widths[i], '-')+
                               (bases[i] if i < len(reference) else '')
                               for i in range(len(reference)+1))
    return output


def iupac_consensus(aligned):
    from Bio.Data.IUPACData import ambiguous_dna_values
    codes = {frozenset(value): key for key, value in ambiguous_dna_values.items() if key != 'X'}
    if not aligned or len({len(seq) for seq in aligned.values()}) != 1:
        return None
    # There is no IUPAC character for presence/absence of a base. Preserve the
    # gapped alignment and originals, rather than silently deleting insertions.
    if any('-' in seq for seq in aligned.values()):
        return None
    consensus = []
    for column in zip(*aligned.values()):
        bases = frozenset(base for symbol in column for base in ambiguous_dna_values.get(symbol, 'ACGT'))
        consensus.append(codes.get(bases, 'N'))
    return ''.join(consensus)


def write_variants(sample, summary):
    from itsme_reporting import summarize_itsme, first_file, read_rows, interval
    from mito_pipeline import atomic_json
    sample = Path(sample)
    output = sample/'ITSME'/'variants'
    if (sample/'ITSME').is_symlink() or output.is_symlink():
        raise ValueError('Refusing linked ITS variants directory')
    cells, loci = summarize_itsme(sample, summary)
    sequences = fasta_records(first_file(sample, ['reported_loci.fasta','complete_rDNA_loci.fasta']))
    report = first_file(sample, ['master_summary.csv','master_summary.tsv'])
    native = {row.get('contig') or row.get('locus'): row for row in read_rows(report)[0]} if report else {}
    cassette_records = fasta_records(first_file(sample, ['complete_ITS.fasta']))
    records, taxa = {}, {}
    omitted = []
    for locus in loci:
        name = locus['locus']; row = native.get(name, {}); seq = sequences.get(name, '')
        spans = [interval(row.get(field), len(seq)) for field in ['ITS1_coordinates','5.8S_coordinates','ITS2_coordinates']]
        lineage = locus.get('consensus_taxonomy','').strip()
        if not lineage or 'PASS' not in locus.get('taxonomy_status', ''):
            continue
        if seq and all(spans):
            start, end = min(a for a,b in spans), max(b for a,b in spans)
            cassette = seq[start-1:end]
        else:
            cassette = cassette_records.get(name, '')
        if not 100 <= len(cassette) <= 10000 or len(records) >= 64:
            omitted.append(name); continue
        records[name], taxa[name] = cassette, lineage.casefold()
    groups = []
    cache = {}
    def compatible(a, b):
        key = tuple(sorted((a,b)))
        if key not in cache:
            # Reject obvious length differences before quadratic-time alignment.
            x, y = records[a], records[b]
            cache[key] = (taxa[a] == taxa[b] and min(len(x),len(y))/max(len(x),len(y)) >= .98
                          and pair_alignment(x,y)[2] >= .99)
        return cache[key]
    for name in sorted(records, key=lambda key:(-len(records[key]),key)):
        group = next((group for group in groups if all(compatible(name, other) for other in group)), None)
        if group is None:
            groups.append([name])
        else:
            group.append(name)
    result = {'definition':'Compatible ITS cassette sequence groups; not phased haplotype counts',
              'minimum_pairwise_identity':.99, 'records_considered':len(records),
              'records_omitted_by_size_or_count_limit':omitted,
              'distinct_cassette_count':len({(taxa[name],sequence) for name,sequence in records.items()}), 'groups':[]}
    output.mkdir(parents=True, exist_ok=True)
    def write_fasta(path, rows):
        if path.is_symlink():
            raise ValueError('Refusing linked variant output')
        path.write_text(''.join(f'>{name}\n{sequence}\n' for name, sequence in rows.items()))
    unique_records, seen = {}, set()
    for name, sequence in records.items():
        key = taxa[name], sequence
        if key not in seen:
            unique_records[name] = sequence
            seen.add(key)
    write_fasta(output/'cassette_variants.fasta', unique_records)
    for number, group in enumerate(groups, 1):
        label = f'ITS_GROUP_{number:03d}'
        aligned = star_alignment({name:records[name] for name in group})
        distinct = len({records[name] for name in group})
        consensus = iupac_consensus(aligned) if distinct > 1 else None
        alignment_file = output/(label+'.alignment.fasta')
        consensus_file = output/(label+'.iupac.fasta')
        if distinct > 1:
            write_fasta(alignment_file, aligned)
        elif alignment_file.exists():
            alignment_file.unlink()
        if consensus:
            write_fasta(consensus_file, {label:consensus})
        elif consensus_file.exists():
            consensus_file.unlink()
        result['groups'].append({'id':label, 'members':group,
            'distinct_sequences':distinct,
            'polymorphic_columns':sum(len(set(column)) > 1 for column in zip(*aligned.values())),
            'indels':any('-' in seq for seq in aligned.values()),
            'alignment':str(alignment_file.relative_to(sample)) if distinct > 1 else '',
            'consensus':str(consensus_file.relative_to(sample)) if consensus else ''})
    atomic_json(output/'summary.json', result)
    return result
