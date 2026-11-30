# gene-condition_counts current version

This folder contains the current scripts for the AoU/Verily gene-condition workflow.

## Intended modes

### Specific-variant smoke test, no VAT requirement

Use this first to test VDS access and genotype classification.

```bash
cd /home/dataproc/workspace/gene-condition_counts

cat > ctsc_test_variant.tsv <<'EOF'
vid
chr11-88294041-T-C
EOF

python bin/get_gene_cds_intervals.py \
  --gene CTSC \
  --reference-genome GRCh38 \
  --output gene_cds_intervals.tsv

python bin/extract_gene_carrier_status_hail.py \
  --gene CTSC \
  --vds-path gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/vds/hail.vds \
  --vat-path gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/aux/vat/vat_complete.bgz.tsv.gz \
  --intervals gene_cds_intervals.tsv \
  --reference-genome GRCh38 \
  --coding-terms missense_variant,stop_gained,stop_lost,start_lost,frameshift_variant,inframe_insertion,inframe_deletion,splice_acceptor_variant,splice_donor_variant,protein_altering_variant,synonymous_variant \
  --min-call-fraction 0.95 \
  --google-project wb-glossy-mango-3 \
  --variant-list ctsc_test_variant.tsv \
  --require-coding false \
  --variants-output selected_variants.tsv.bgz \
  --status-output participant_gene_status.tsv.bgz
```

Then inspect:

```bash
zcat selected_variants.tsv.bgz | head
zcat participant_gene_status.tsv.bgz | head
zcat participant_gene_status.tsv.bgz | cut -f7 | sort | uniq -c
```

## Notes

- Local variant-list files are read with pandas on the driver, then converted to a Hail Table with `hl.Table.parallelize()`.
- When `--variant-list` is supplied, the VDS is prefiltered to exact variant positions before densification.
- When `--variant-list` is absent, the VDS is prefiltered to gene intervals before densification.
- When `--variant-list` is supplied and `--require-coding false`, VAT import is skipped.
- Gene-wide coding analysis still uses VAT.

## Running the Nextflow pipeline in the AoU Controlled Tier

The managed Workbench Nextflow runner (GCP Batch executor) cannot run in the
Controlled Tier: Batch VMs have no internet access, so Nextflow cannot download
the `nf-google` plugin and fails at startup (the confusing
`UnknownFormatConversionException: Conversion = '4'` is Nextflow bug
nextflow-io/nextflow#6610 hiding that network error).

Instead, run Nextflow with the **local executor from inside the Dataproc (Hail)
app**, where Hail/Spark and BigQuery already work:

```bash
cd /home/dataproc/workspace/gene-condition-counts
pip install -r requirements.txt   # scipy is needed for Fisher p-values
nextflow -version                 # see "Installing Nextflow offline" if missing

export RESULTS_BUCKET=gs://<your-workspace-bucket>   # optional
./run_local.sh CTSC
```

Rules that keep Nextflow from needing the internet:

- `--outdir` must be a local path. `gs://` outputs need `nf-google`.
  `run_local.sh` writes locally and then copies to `$RESULTS_BUCKET` with gsutil.
- Pass `gs://` inputs (`--variant_list`, `--intervals`) as strings. The processes
  copy them with gsutil, so Nextflow never stages cloud files itself.
- `NXF_OFFLINE=true` is set by `run_local.sh`.

### Gene intervals without Ensembl

`GET_GENE_CDS_INTERVALS` calls `https://rest.ensembl.org`. Test from the app:

```bash
curl -sS -m 10 https://rest.ensembl.org/info/ping?content-type=application/json
```

If that is blocked, run `bin/get_gene_cds_intervals.py --gene CTSC --output
CTSC_gene_cds_intervals.tsv` on any machine with internet (these are public
gene coordinates, not participant data), upload the TSV to the workspace
bucket, and pass `--intervals gs://<bucket>/CTSC_gene_cds_intervals.tsv`.

### Installing Nextflow offline

If `nextflow` is not already in the app and it cannot download itself, get the
self-contained `nextflow-25.10.2-dist` file from the Nextflow GitHub releases on
a machine with internet, upload it to the workspace bucket, then in the app:

```bash
gsutil cp gs://<bucket>/tools/nextflow-25.10.2-dist ~/bin/nextflow
chmod +x ~/bin/nextflow && export PATH=~/bin:$PATH
NXF_OFFLINE=true nextflow -version
```

Java 17+ is required. `java -version` should show it on the Dataproc image.
