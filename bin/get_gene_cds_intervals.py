#!/usr/bin/env python3

import argparse
import sys
import time
from typing import Dict, List

import pandas as pd
import requests


ENSEMBL_SERVER = "https://rest.ensembl.org"


def request_json(url: str, params: Dict = None, retries: int = 3) -> Dict:
    headers = {"Content-Type": "application/json"}

    for attempt in range(retries):
        response = requests.get(url, headers=headers, params=params, timeout=60)

        if response.status_code == 200:
            return response.json()

        if response.status_code in {429, 500, 502, 503, 504} and attempt < retries - 1:
            time.sleep(2 ** attempt)
            continue

        raise RuntimeError(
            f"Ensembl request failed: {response.status_code} {response.text}"
        )

    raise RuntimeError("Ensembl request failed after retries")


def normalize_contig(seq_region_name: str) -> str:
    if seq_region_name.startswith("chr"):
        return seq_region_name
    return f"chr{seq_region_name}"


def get_gene_id(gene: str) -> str:
    url = f"{ENSEMBL_SERVER}/xrefs/symbol/homo_sapiens/{gene}"
    records = request_json(url)

    gene_records = [
        r for r in records
        if r.get("type") == "gene"
    ]

    if not gene_records:
        raise ValueError(f"No Ensembl gene record found for symbol: {gene}")

    return gene_records[0]["id"]


def get_gene_record(gene_id: str) -> Dict:
    url = f"{ENSEMBL_SERVER}/lookup/id/{gene_id}"
    return request_json(url, params={"expand": 1})


def extract_cds_intervals(gene: str, gene_record: Dict) -> pd.DataFrame:
    rows: List[Dict] = []

    transcripts = gene_record.get("Transcript", [])

    canonical_transcripts = [
        tx for tx in transcripts
        if tx.get("is_canonical") == 1
    ]

    selected_transcripts = canonical_transcripts or transcripts

    for tx in selected_transcripts:
        transcript_id = tx.get("id")
        strand = tx.get("strand")

        for exon in tx.get("Exon", []):
            # This emits exon intervals for coding-filter preselection.
            # The downstream VAT consequence filter determines coding status.
            start = exon.get("start")
            end = exon.get("end")
            contig = normalize_contig(exon.get("seq_region_name"))

            if start is None or end is None:
                continue

            rows.append(
                {
                    "gene_symbol": gene,
                    "transcript_id": transcript_id,
                    "contig": contig,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                    "source": "ensembl_exon_interval_for_coding_filtering",
                }
            )

    if not rows:
        raise ValueError(f"No transcript intervals found for gene: {gene}")

    df = pd.DataFrame(rows)

    df = (
        df.sort_values(["contig", "start", "end"])
          .drop_duplicates(["contig", "start", "end", "transcript_id"])
          .reset_index(drop=True)
    )

    return df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gene", required=True)
    parser.add_argument("--reference-genome", default="GRCh38")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    if args.reference_genome != "GRCh38":
        print(
            f"Warning: this script assumes Ensembl GRCh38 coordinates; got {args.reference_genome}",
            file=sys.stderr,
        )

    gene_id = get_gene_id(args.gene)
    gene_record = get_gene_record(gene_id)
    intervals = extract_cds_intervals(args.gene, gene_record)

    intervals.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
