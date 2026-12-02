#!/usr/bin/env bash
# Run gene-condition-counts inside the Verily Workbench Dataproc (Hail) app
# in the All of Us Controlled Tier, using Nextflow's local executor.
#
# Usage:
#   ./run_local.sh GENE [extra nextflow args...]
#
# Example:
#   ./run_local.sh CTSC
#   ./run_local.sh CTSC --intervals gs://<your-bucket>/ref/CTSC_gene_cds_intervals.tsv
#   ./run_local.sh CTSC --variant_list $PWD/ctsc_test_variant.tsv --require_coding false
#   ./run_local.sh --detach CTSC          # long run in the background, safe to close the tab
#
# Required environment (Workbench usually sets the first two in the app):
#   GOOGLE_CLOUD_PROJECT   workspace billing project (e.g. wb-glossy-mango-3)
#   WORKSPACE_CDR          AoU CDR BigQuery dataset (project.dataset)
#   RESULTS_BUCKET         optional; gs:// prefix to copy results to afterwards

set -euo pipefail

# --detach: run in the background, fully cut off from the terminal, and log to
# run_<GENE>_<timestamp>.log. Use this for long runs. A plain "nohup ... &" can
# get Nextflow suspended (state T) when it touches the terminal.
if [ "${1:-}" = "--detach" ]; then
  shift
  G="${1:?Usage: ./run_local.sh --detach GENE [extra nextflow args]}"
  LOG="$(pwd)/run_${G}_$(date +%Y%m%d_%H%M%S).log"
  setsid nohup bash "${BASH_SOURCE[0]}" "$@" > "$LOG" 2>&1 < /dev/null &
  echo "Started in background (PID $!). Log: $LOG"
  echo "Follow it with: tail -f $LOG"
  exit 0
fi

GENE="${1:?Usage: ./run_local.sh GENE [extra nextflow args]}"
shift

: "${GOOGLE_CLOUD_PROJECT:?Set GOOGLE_CLOUD_PROJECT to the workspace project}"
: "${WORKSPACE_CDR:?Set WORKSPACE_CDR to the AoU CDR dataset (project.dataset)}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUN_ID="${GENE}_$(date +%Y%m%d_%H%M%S)"
OUTDIR="${SCRIPT_DIR}/results/${RUN_ID}"

# Never try to reach the public plugin registry or GitHub.
export NXF_OFFLINE=true

# Plain line-by-line progress when output goes to a file instead of a terminal.
[ -t 1 ] || export NXF_ANSI_LOG=false

# Dataproc sets JAVA_HOME to Java 11 for Spark/Hail, but Nextflow needs 17+.
# Run Nextflow on the java found on PATH (or NXF_JAVA_HOME if you set it),
# and hand the original JAVA_HOME back to the pipeline steps (see
# beforeScript in nextflow.config) so Hail/Spark still use Java 11.
export TASK_JAVA_HOME="${JAVA_HOME:-}"
if [ -z "${NXF_JAVA_HOME:-}" ]; then
  NXF_JAVA_HOME="$(dirname "$(dirname "$(readlink -f "$(command -v java)")")")"
  export NXF_JAVA_HOME
fi
echo "Nextflow Java: ${NXF_JAVA_HOME}   Pipeline-step JAVA_HOME: ${TASK_JAVA_HOME:-<unset>}"

nextflow run "${SCRIPT_DIR}/main.nf" \
  --gene "${GENE}" \
  --google_project "${GOOGLE_CLOUD_PROJECT}" \
  --cdr_dataset "${WORKSPACE_CDR}" \
  --outdir "${OUTDIR}" \
  "$@"

echo "Results written to ${OUTDIR}"

if [ -n "${RESULTS_BUCKET:-}" ]; then
  gsutil -m cp -r "${OUTDIR}" "${RESULTS_BUCKET%/}/gene-condition-counts/"
  echo "Copied to ${RESULTS_BUCKET%/}/gene-condition-counts/${RUN_ID}"
fi
