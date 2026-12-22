# MitoMine databases

## 2. GetOrganelle animal mitochondrial databases

Install the seed and label databases in the GetOrganelle environment MitoMine will
use. On TheBelly, `getorganelle` is checked before `mito-getorganelle`:

```bash
/home/ark/miniconda3/bin/conda run --no-capture-output \
  -p /home/ark/miniconda3/envs/getorganelle \
  get_organelle_config.py --add animal_mt
```

Run setup as the same user that runs MitoMine. GetOrganelle uses its per-user
configuration directory by default; a configured `GETORG_PATH` changes that
location and must be the same during setup and execution. GetOrganelle's helper
downloads and initializes its resources; MitoMine does not build these itself.
For download problems, use the upstream
[local-file initialization instructions](https://github.com/Kinggerm/GetOrganelleDB).

## 3. MITOS annotation models

For this animal mitochondrial workflow, download the pinned **refseq89m** release
from the [MITOS reference-data record](https://zenodo.org/records/4284483).
Skip this step if `/home/ark/MAB/NOAA/mitos_data/refseq89m` is already extracted.

```bash
mkdir -p /home/ark/MAB/NOAA/mitos_data

curl --fail --location --retry 3 \
  https://zenodo.org/records/4284483/files/refseq89m.tar.bz2 \
  --output /home/ark/MAB/NOAA/mitos_data/refseq89m.tar.bz2

printf '%s\n' 'bb6325e27612e61a6995e88e8ffcecf8  /home/ark/MAB/NOAA/mitos_data/refseq89m.tar.bz2' \
  | md5sum --check && \
tar -xjf /home/ark/MAB/NOAA/mitos_data/refseq89m.tar.bz2 \
  -C /home/ark/MAB/NOAA/mitos_data
```

The checksum is published with that release. The resulting directory must be:

```text
/home/ark/MAB/NOAA/mitos_data/refseq89m/
```

Pass its **parent directory** as `--mitos-refdir`, and `refseq89m` as
`--mitos-refseqver`. Do not pass the archive or repeat `refseq89m` in the parent
path. This archive contains annotation models/databases, not the per-sample
GenBank references used for assembly and reference-gene screening.

## 4. Annotated mitochondrial reference genomes

If `/home/ark/MAB/NOAA/mitos_genbank` already contains your downloaded single-record
`.gb` files, reuse it. To prepare a collection from scratch, download the genomic
GenBank flat files from the official
[NCBI RefSeq mitochondrial release directory](https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/).
Use **`.genomic.gbff.gz`**, which includes sequence, features and taxonomy.

```bash
mkdir -p /home/ark/MAB/NOAA/refseq_mito_download

wget --continue --recursive --level=1 --no-parent --no-directories \
  --accept 'mitochondrion.*.genomic.gbff.gz' \
  --directory-prefix /home/ark/MAB/NOAA/refseq_mito_download \
  https://ftp.ncbi.nlm.nih.gov/refseq/release/mitochondrion/
```

The download pattern includes all numbered genomic GenBank volumes, without
downloading the separate protein/FASTA releases. Save the download date and release
information with your database records; this NCBI directory is updated over time.

MitoMine expects **one annotated genome per file**. Split the downloaded volumes
and retain animal records using Biopython from the existing controller environment:

```bash
/home/ark/miniconda3/envs/itsme/bin/python - <<'PY'
import gzip
import re
from pathlib import Path
from Bio import SeqIO

source = Path('/home/ark/MAB/NOAA/refseq_mito_download')
destination = Path('/home/ark/MAB/NOAA/mitos_genbank')
archives = sorted(source.glob('mitochondrion.*.genomic.gbff.gz'))
if not archives:
    raise SystemExit('No genomic GenBank archives found; check the download.')
destination.mkdir(parents=True, exist_ok=True)
written = existing = 0
for archive in archives:
    with gzip.open(archive, 'rt') as handle:
        for record in SeqIO.parse(handle, 'genbank'):
            if not {'Metazoa', 'Animalia'}.intersection(record.annotations.get('taxonomy', [])):
                continue
            if not re.fullmatch(r'[A-Za-z0-9_.-]+', record.id):
                raise ValueError('Unexpected accession: ' + record.id)
            output = destination / (record.id + '.gb')
            if output.exists():
                existing += 1
                continue
            temporary = output.with_suffix('.gb.tmp')
            SeqIO.write(record, temporary, 'genbank')
            temporary.replace(output)
            written += 1
print(f'Prepared {written} animal GenBank records; kept {existing} existing files.')
PY
```

This preserves the annotations; renaming a FASTA to `.gb` would not. Existing
accession files are left in place. For a clean later release, prepare a new
database directory instead of mixing reference snapshots.

At first execution, MitoMine creates `tortuga_reference_index.sqlite` automatically
and caches unchanged records. It filters records for animal mitochondrial
annotation, usable CDS/rRNA features, genetic code and configured length bounds;
not every downloaded record will be eligible. Reference names are matched up the
supplied taxonomy hierarchy. No BLAST reference-selection index is needed.

NOVOPlasty receives a derived COX1 seed, MitoFinder the annotated GenBank genome,
mtGrasp its nucleotide sequence, and the gene screen its CDS/rRNA queries.
MitoMine derives these products automatically; you do not need to build separate
mitochondrial protein or nucleotide BLAST databases manually.

## 5. BOLD COI references and taxonomy

Open the official [BOLD data packages page](https://boldsystems.org/data/data-packages/).
Select a public reference snapshot and download its **TSV containing barcode
sequences and taxonomy**, not just its FASTA or JSON package descriptor. Follow
any account/sign-in steps required by BOLD's download page. Extract the TSV if it
is inside an archive; `prepare_bold.py` also reads a gzip-compressed TSV directly.

To reproduce the current Belly library, select **02-Oct-2026**
([snapshot page](https://bench.boldsystems.org/index.php/datapackage?id=BOLD_Public.02-Oct-2026))
and place the extracted TSV at:

```text
/home/ark/MAB/NOAA/BOLD/BOLD_Public.02-Oct-2026.tsv
```

Prepare it with:

```bash
/home/ark/miniconda3/bin/conda run --no-capture-output \
  -p /home/ark/miniconda3/envs/itsme \
  python /home/ark/MAB/bin/MitoMine/prepare_bold.py \
  /home/ark/MAB/NOAA/BOLD/BOLD_Public.02-Oct-2026.tsv \
  --source 'BOLD public snapshot 02-Oct-2026; https://bench.boldsystems.org/index.php/datapackage?id=BOLD_Public.02-Oct-2026' \
  -o /home/ark/MAB/NOAA/BOLD/prepared_fixed
```

Use an empty/new output directory. **Skip preparation if your existing
`prepared_fixed` directory already contains the following three files:**

```text
/home/ark/MAB/NOAA/BOLD/prepared_fixed/coi.fasta
/home/ark/MAB/NOAA/BOLD/prepared_fixed/metadata.tsv
/home/ark/MAB/NOAA/BOLD/prepared_fixed/provenance.json
```

The helper selects eligible COI records, creates matching FASTA/metadata IDs,
retains taxonomy/source information and records input provenance. Its TSV field
limit already supports large BOLD exports. The package's JSON descriptor is not
the `metadata.tsv` expected by MitoMine; that TSV is generated by this helper.

Use both files from the **same preparation**. Do not combine the older 2025 BOLD
FASTA/BLAST files with 2026 metadata. MitoMine builds its own BOLD BLAST index from
`coi.fasta` on the first run, so no manual `makeblastdb` is required.
Allow space for the downloaded/extracted export, prepared FASTA/metadata and the
temporary BLAST index. The existing full prepared Belly library alone is about
16 GB; preparation is not a small download or an in-place conversion.
