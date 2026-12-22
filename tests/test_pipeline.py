import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import time

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import mito_pipeline as m


@pytest.fixture
def fixture(tmp_path):
    reads=tmp_path/"reads with spaces"
    reads.mkdir()
    for mate in [1,2]:
        with gzip.open(reads/f"W30877_{mate}.fq.gz","wt") as f:
            for i in range(20):
                f.write(f"@read{i}/{mate}\n"+"ACGT"*40+"\n+\n"+"I"*160+"\n")
    rng=random.Random(12)
    sequence="".join(rng.choices("ACGT",k=12000))
    seqpath=tmp_path/"sequence.txt"
    seqpath.write_text(sequence)
    rec=SeqRecord(Seq(sequence),id="TEST",description="test reference")
    rec.annotations["molecule_type"]="DNA"
    for i,gene in enumerate(["COI","ND1","CYTB"]):
        rec.features.append(SeqFeature(FeatureLocation(i*1000,i*1000+600),type="CDS",
                                      qualifiers={"gene":[gene],"translation":["M"+"A"*199]}))
    rec.features.append(SeqFeature(FeatureLocation(8000,9000),type="rRNA",qualifiers={"gene":["rrnS"]}))
    gb=tmp_path/"reference.gb"
    SeqIO.write(rec,gb,"genbank")
    sheet=tmp_path/"samples.tsv"
    m.write_table(sheet,[{"sample":"W30877","target_taxon":"Target species","mt_code":5,"reference_gb":str(gb)}],
                  ["sample","target_taxon","mt_code","reference_gb"])
    bold=tmp_path/"bold.fasta"
    bold.write_text(">barcode1\n"+sequence[:650]+"\n>barcode2\n"+sequence[1000:1650]+"\n")
    meta=tmp_path/"bold.tsv"
    m.write_table(meta,[{"sequence_id":"barcode1","processid":"BOLD1","taxon":"Target species",
                        "lineage":"Animalia;Target genus;Target species","source":"BOLD test fixture"},
                       {"sequence_id":"barcode2","processid":"BOLD2","taxon":"Other species",
                        "lineage":"Animalia;Other genus;Other species","source":"BOLD test fixture"}],
                  ["sequence_id","processid","taxon","lineage","source"])
    refdir=tmp_path/"mitos_refs"
    (refdir/"release").mkdir(parents=True)
    itsmedb=tmp_path/"itsme_db"
    itsmedb.mkdir()
    trace=tmp_path/"trace.jsonl"
    scenario=tmp_path/"scenario.json"
    config=tmp_path/"config.json"
    commands={k:[sys.executable,str(ROOT/"tests/mock_tools.py"),str(scenario),k] for k in m.DEFAULT_COMMANDS}
    config.write_text(json.dumps({"commands":commands}))
    out=tmp_path/"results"
    # Existing acceptance-policy regressions exercise the explicitly retained
    # legacy mode. Circle-first integration cases override this below.
    argv=[str(reads),"--recovery-policy","acceptance","--samples",str(sheet),"--bold-fasta",str(bold),"--bold-metadata",str(meta),
          "--mitos-refdir",str(refdir),"--mitos-refseqver","release","--config",str(config),"-o",str(out),"--keep-intermediates"]

    def run(methods,extra=(),fail=()):
        scenario.write_text(json.dumps({"trace":str(trace),"sequence":str(seqpath),"methods":methods,"fail":list(fail)}))
        code=m.main(argv+list(extra))
        events=[json.loads(x) for x in trace.read_text().splitlines()] if trace.exists() else []
        return code,events
    return {"run":run,"out":out,"reads":reads,"sheet":sheet,"trace":trace,"itsmedb":itsmedb,"argv":argv}


def summary(f):
    return json.loads((f["out"]/"W30877/final/summary.json").read_text())


def test_automatic_reference_and_code_from_taxon_only_sheet(fixture,tmp_path):
    catalog=tmp_path/"genbank"
    catalog.mkdir()
    source=tmp_path/"reference.gb"
    record=SeqIO.read(source,"genbank")
    record.annotations.update(organism="Target species",taxonomy=["Eukaryota","Metazoa","Target"],topology="circular")
    record.description="Target species mitochondrion, complete genome"
    for feature in record.features:
        if feature.type=="CDS":
            feature.qualifiers["transl_table"]=["5"]
    SeqIO.write(record,catalog/"selected.gb","genbank")
    m.write_table(fixture["sheet"],[{"sample":"W30877","target_taxon":"Target species"}],
                  ["sample","target_taxon"])
    code,events=fixture["run"]({"novoplasty":{"circular":True,"complete":True}},
                              ["--genbank-dir",str(catalog)])
    assert code==0
    with (fixture["out"]/"reference_selection.tsv").open() as handle:
        rows=list(csv.DictReader(handle,delimiter="\t"))
    assert rows[0]["reference_gb"]==str(catalog/"selected.gb")
    assert rows[0]["code_source"]=="GenBank_CDS"
    assert rows[0]["match_level"]=="exact_taxon"
    assert summary(fixture)["target_taxon"]=="Target species"
    with (fixture["out"]/"resolved_samples.tsv").open() as handle:
        resolved=list(csv.DictReader(handle,delimiter="\t"))
    assert resolved[0]["mt_code"]=="5"


def test_family_reference_preserves_target_taxonomy_and_extra_metadata(fixture,tmp_path):
    catalog=tmp_path/"genbank"
    catalog.mkdir()
    record=SeqIO.read(tmp_path/"reference.gb","genbank")
    record.annotations.update(organism="Relative species",
                              taxonomy=["Eukaryota","Metazoa","Annelida","Targetida","Targetidae","Relative"])
    record.description="Relative species mitochondrion, complete genome"
    for feature in record.features:
        if feature.type=="CDS":
            feature.qualifiers["transl_table"]=["5"]
    SeqIO.write(record,catalog/"family.gb","genbank")
    input_row={"sample":"W30877","target_taxon":"Target species","Genus":"Target",
               "Species":"species","Family":"Targetidae","Order":"Targetida",
               "Phylum":"Annelida","AphiaID":"1234","original_identification":"Target (Subgenus) species"}
    m.write_table(fixture["sheet"],[input_row],list(input_row))
    code,events=fixture["run"]({"novoplasty":{"circular":True,"complete":True}},
                              ["--genbank-dir",str(catalog)])
    assert code==0
    with (fixture["out"]/"reference_selection.tsv").open() as handle:
        selected=list(csv.DictReader(handle,delimiter="\t"))[0]
    assert selected["match_rank"]=="family" and selected["matched_taxon"]=="Targetidae"
    with (fixture["out"]/"resolved_samples.tsv").open() as handle:
        resolved=list(csv.DictReader(handle,delimiter="\t"))[0]
    assert all(resolved[key]==value for key,value in input_row.items())
    result=summary(fixture)
    assert result["target_taxon"]=="Target species"
    assert result["taxonomy"]["family"]=="Targetidae"
    assert result["best_candidate"]["target_status"]=="confirmed_target"


def test_all_fallbacks_then_graph_recovery_with_confirmed_rescue(fixture):
    methods={"novoplasty":{"circular":False,"complete":False},
             "getorganelle":{"circular":False,"complete":True,"target":"no"},
             "mitofinder":{"complete":False},"mtgrasp":{"circular":False,"complete":False},
             "getorganelle_assembly":{"circular":True,"complete":True}}
    code,events=fixture["run"](methods)
    assert code==0
    names=[e["tool"] for e in events if e["tool"] in m.READ_METHODS]
    assert names==list(m.READ_METHODS)
    graph=next(e for e in events if e["tool"]=="getorganelle_assembly")
    assert "-g" in graph["args"] and "-s" not in graph["args"]
    assert "mitofinder_assembly" not in [e["tool"] for e in events]
    assert summary(fixture)["winning_method"]=="getorganelle_assembly"
    seeds=list((fixture["out"]/"W30877").rglob("rescue_seed.json"))
    assert seeds
    assert all(json.loads(p.read_text())["target_status"]=="confirmed_target" for p in seeds)
    assert all("getorganelle_" not in json.loads(p.read_text())["candidate_id"] for p in seeds)


def test_default_compaction_preserves_deliverables_and_resumes_without_reassembly(fixture):
    fixture["argv"].remove("--keep-intermediates")
    raw_before={p:p.read_bytes() for p in fixture["reads"].iterdir()}
    methods={"novoplasty":{"circular":True,"complete":True}}
    code,events=fixture["run"](methods,["--pipeline","mitolooper"])
    assert code==0
    root=fixture["out"]/"W30877"
    final=root/"final"
    assert all(event['tool'] != 'itsme' for event in events)
    assert json.loads((root/'MitoLooper/results.json').read_text())['pipeline'] == 'MitoMine'
    assert (root/"MitoLooper/mitos_result.gff").exists()
    assert (root/"MitoLooper/wgs_assembly_graph.fastg").exists()
    assert (root/"MitoLooper/wgs_contigs.fasta").exists()
    assert not (root/"03_wgs").exists() and not (root/"02_itsme").exists()
    assert not list(root.rglob("*.fq.gz")) and not list(root.rglob("*.fastq.gz"))
    assert not (fixture["out"]/"bold_reference/coi.nsq").exists()
    assert (root/"qc/fastp.html").exists()
    result=summary(fixture)
    assert Path(result["best_candidate"]["fasta"]).exists()
    assert result["annotation_dir"]==str(root/"MitoLooper")
    assert {p:p.read_bytes() for p in fixture["reads"].iterdir()}==raw_before
    before=len(events)
    code,events=fixture["run"](methods,["--pipeline","mitolooper","--resume"])
    assert code==0 and len(events)==before
