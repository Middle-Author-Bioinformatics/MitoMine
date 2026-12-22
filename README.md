# MitoMine

Standalone mitochondrial recovery and annotation extracted from ITSMito
2.6.1 (d3cd2a385a32ee245ed5bd81e375518fd770efe3). No ITSME checkout
or MITSscan controller is required. Install the external programs in the
[database and tool guide](DATABASES.md) and configure their command prefixes
using config.example.json. The historical Conda environment called itsme
can still supply shared executables.

```bash
./mitomine --help
./mitomine -i reads --make-sample-sheet samples.tsv
# Fill in the sample sheet before running
./mitomine -i reads -o results --samples samples.tsv \
  --genbank-dir references --bold-fasta coi.fasta --bold-metadata coi.tsv \
  --mitos-refdir /path/to/mitos --mitos-refseqver refseq89m \
  --config config.json -t 16 -m 64
```

NOVOPlasty, GetOrganelle, MitoFinder and mtGrasp run in sequence until a
circle is recovered. If needed, whole-genome assembly supplies a graph and
contigs for further recovery. The existing circle-first default, optional
acceptance policy, COI assessment and MITOS2 annotation are unchanged.
A circle alone does not establish taxonomy or completeness.

The original MitoLooper output directory is retained for compatibility.
Read final/summary.json, MitoLooper/results.json and cohort_summary.csv.
The disabled ITSME status and shared evidence readers preserve the previous
output schema. MITSscan provides combined runs and the HTML dashboard.
Run tests with `python -m pytest -q` using pytest and Biopython.
