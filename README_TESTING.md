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
