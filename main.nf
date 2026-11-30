nextflow.enable.dsl = 2

params.gene = null

params.vds_path = "gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/vds/hail.vds"
params.vat_path = "gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/aux/vat/vat_complete.bgz.tsv.gz"

params.cdr_dataset = null
params.google_project = null
params.outdir = null

params.reference_genome = "GRCh38"
params.min_call_fraction = 0.95

params.variant_list = null

// Optional: precomputed gene_cds_intervals.tsv (local path or gs://).
// Use this if rest.ensembl.org is not reachable from the workspace.
params.intervals = null
params.require_coding = true
params.condition_batch_size = 10000

params.coding_terms = [
    "missense_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "inframe_insertion",
    "inframe_deletion",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "protein_altering_variant",
    "synonymous_variant"
].join(",")


process GET_GENE_CDS_INTERVALS {

    tag "${gene}"

    publishDir "${params.outdir}/01_intervals", mode: "copy"

    input:
    val gene
    val reference_genome
    val precomputed_intervals

    output:
    path "gene_cds_intervals.tsv", emit: intervals

    script:
    if (precomputed_intervals)
    """
    set -euo pipefail
    if [[ "${precomputed_intervals}" == gs://* ]]; then
      gsutil cp "${precomputed_intervals}" gene_cds_intervals.tsv
    else
      cp "${precomputed_intervals}" gene_cds_intervals.tsv
    fi
    test -s gene_cds_intervals.tsv
    """
    else
    """
    python3 ${projectDir}/bin/get_gene_cds_intervals.py \\
      --gene "${gene}" \\
      --reference-genome "${reference_genome}" \\
      --output gene_cds_intervals.tsv
    """

    stub:
    """
    cat > gene_cds_intervals.tsv <<EOF
gene_symbol	transcript_id	contig	start	end	strand	source
${gene}	stub_transcript	chr11	88294040	88294042	1	stub
EOF
    """
}


process EXTRACT_GENE_CARRIER_STATUS_HAIL {

    tag "${gene}"

    publishDir "${params.outdir}/02_genotype_status", mode: "copy"

    input:
    val gene
    val vds_path
    val vat_path
    path intervals_tsv
    val reference_genome
    val coding_terms
    val min_call_fraction
    val google_project
    val variant_list
    val require_coding

    output:
    path "selected_variants.tsv.bgz", emit: selected_variants
    path "participant_gene_status.tsv.bgz", emit: participant_status

    script:
    // Pass the value through as text: on newer Nextflow, "--require_coding false"
    // from the command line arrives as the string "false", which Groovy treats
    // as true. The Python script parses true/false itself.
    def require_coding_arg = "--require-coding ${require_coding}"

    """
    set -euo pipefail

    VARIANT_LIST_ARG=""

    if [ "${variant_list}" != "null" ] && [ -n "${variant_list}" ]; then
      if [[ "${variant_list}" == gs://* ]]; then
        gsutil cp "${variant_list}" variant_list.tsv
      else
        cp "${variant_list}" variant_list.tsv
      fi

      VARIANT_LIST_ARG="--variant-list variant_list.tsv"
    fi

    python3 ${projectDir}/bin/extract_gene_carrier_status_hail.py \\
      --gene "${gene}" \\
      --vds-path "${vds_path}" \\
      --vat-path "${vat_path}" \\
      --intervals ${intervals_tsv} \\
      --reference-genome "${reference_genome}" \\
      --coding-terms "${coding_terms}" \\
      --min-call-fraction "${min_call_fraction}" \\
      --google-project "${google_project}" \\
      \${VARIANT_LIST_ARG} \\
      ${require_coding_arg} \\
      --variants-output selected_variants.tsv.bgz \\
      --status-output participant_gene_status.tsv.bgz

    # Hail may write relative export paths to HDFS instead of the local
    # Nextflow work directory. Copy them back if needed.
    if [ ! -f selected_variants.tsv.bgz ]; then
      hadoop fs -copyToLocal -f selected_variants.tsv.bgz ./selected_variants.tsv.bgz || true
    fi

    if [ ! -f participant_gene_status.tsv.bgz ]; then
      hadoop fs -copyToLocal -f participant_gene_status.tsv.bgz ./participant_gene_status.tsv.bgz || true
    fi

    test -s selected_variants.tsv.bgz
    test -s participant_gene_status.tsv.bgz

    """

    stub:
    """
    cat > selected_variants.tsv <<EOF
locus	alleles	gene_symbol	contig	position	ref	alt	vid	requested_variant	vat_annotated	gene_symbols	consequences	transcripts
chr11:88294041	["T","C"]	${gene}	chr11	88294041	T	C	chr11-88294041-T-C	true	false	[]	[]	[]
EOF

    cat > participant_gene_status.tsv <<EOF
s	participant_id	gene_symbol	n_selected_variants	n_called_selected_variants	n_carrier_selected_variants	call_fraction	carrier_group
1000000	1000000	${gene}	1	1	0	1.0	non_carrier
1000042	1000042	${gene}	1	1	1	1.0	carrier
EOF

    gzip -c selected_variants.tsv > selected_variants.tsv.bgz
    gzip -c participant_gene_status.tsv > participant_gene_status.tsv.bgz
    """
}


process QUERY_CONDITIONS_BY_STATUS {

    tag "${gene}"

    publishDir "${params.outdir}/03_conditions", mode: "copy"

    input:
    path participant_status
    val google_project
    val cdr_dataset
    val gene
    val condition_batch_size

    output:
    path "participant_conditions_by_status.tsv", emit: condition_rows

    script:
    """
    set -euo pipefail

    gzip -cd participant_gene_status.tsv.bgz > participant_gene_status.tsv

    python3 ${projectDir}/bin/query_conditions_by_status.py \\
      --participant-status participant_gene_status.tsv \\
      --google-project "${google_project}" \\
      --cdr-dataset "${cdr_dataset}" \\
      --gene "${gene}" \\
      --output participant_conditions_by_status.tsv \\
      --batch-size "${condition_batch_size}"
    """

    stub:
    """
    cat > participant_conditions_by_status.tsv <<EOF
participant_id	carrier_group	condition_concept_id	condition_name	first_condition_date	last_condition_date	n_condition_records
1000042	carrier	320128	Essential hypertension	2020-01-01	2020-01-01	1
1000000	non_carrier	320128	Essential hypertension	2020-01-01	2020-01-01	1
EOF
    """
}


process COMPARE_CONDITION_COUNTS {

    tag "${gene}"

    publishDir "${params.outdir}/04_condition_comparison", mode: "copy"

    input:
    path condition_rows
    path participant_status
    val gene

    output:
    path "condition_comparison.tsv", emit: condition_comparison
    path "cohort_summary.tsv", emit: cohort_summary

    script:
    """
    set -euo pipefail

    gzip -cd participant_gene_status.tsv.bgz > participant_gene_status.tsv

    python3 ${projectDir}/bin/compare_condition_counts.py \\
      --conditions participant_conditions_by_status.tsv \\
      --participant-status participant_gene_status.tsv \\
      --gene "${gene}" \\
      --condition-output condition_comparison.tsv \\
      --cohort-output cohort_summary.tsv
    """

    stub:
    """
    cat > condition_comparison.tsv <<EOF
gene_symbol	condition_concept_id	condition_name	carrier_count	noncarrier_count	carrier_total	noncarrier_total	carrier_proportion	noncarrier_proportion	proportion_difference	risk_ratio	odds_ratio_haldane	log_odds_ratio_haldane	log_or_se_haldane	or_ci_lower_95_haldane	or_ci_upper_95_haldane	fisher_exact_p	fdr_bh
${gene}	320128	Essential hypertension	1	1	1	1	1.0	1.0	0.0	1.0	1.0	0.0	1.63	0.04	25.0	1.0	1.0
EOF

    cat > cohort_summary.tsv <<EOF
gene_symbol	carrier_group	n_participants
${gene}	carrier	1
${gene}	non_carrier	1
EOF
    """
}


workflow {

    if (!params.gene) {
        error "Missing required parameter: --gene"
    }

    if (!params.cdr_dataset) {
        error "Missing required parameter: --cdr_dataset"
    }

    if (!params.google_project) {
        error "Missing required parameter: --google_project"
    }

    if (!params.outdir) {
        error "Missing required parameter: --outdir"
    }

    if (params.outdir.toString().startsWith("gs://")) {
        error "--outdir must be a local path (gs:// output needs the nf-google plugin, which cannot be downloaded in the Controlled Tier). Copy results to your bucket afterwards with gsutil."
    }

    intervals_result = GET_GENE_CDS_INTERVALS(
        params.gene,
        params.reference_genome,
        params.intervals ?: ""
    )

    status_result = EXTRACT_GENE_CARRIER_STATUS_HAIL(
        params.gene,
        params.vds_path,
        params.vat_path,
        intervals_result.intervals,
        params.reference_genome,
        params.coding_terms,
        params.min_call_fraction,
        params.google_project,
        params.variant_list ?: "",
        params.require_coding
    )

    conditions_result = QUERY_CONDITIONS_BY_STATUS(
        status_result.participant_status,
        params.google_project,
        params.cdr_dataset,
        params.gene,
        params.condition_batch_size
    )

    COMPARE_CONDITION_COUNTS(
        conditions_result.condition_rows,
        status_result.participant_status,
        params.gene
    )
}
