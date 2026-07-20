#!/usr/bin/env python3

import argparse
import csv
import os
from typing import List

import pandas as pd
from google.cloud import bigquery


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--participant-status", required=True)
    parser.add_argument("--google-project", required=True)
    parser.add_argument("--cdr-dataset", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--batch-size",
        type=int,
        default=10000,
        help="Number of participant IDs per BigQuery batch.",
    )
    return parser.parse_args()


def read_status(path: str) -> pd.DataFrame:
    if path.endswith(".gz") or path.endswith(".bgz"):
        return pd.read_csv(path, sep="\t", compression="gzip")
    return pd.read_csv(path, sep="\t")


def chunks(values: List[str], size: int):
    for i in range(0, len(values), size):
        yield values[i:i + size]


def append_df(path: str, df: pd.DataFrame):
    file_exists = os.path.exists(path)
    df.to_csv(
        path,
        sep="\t",
        index=False,
        mode="a",
        header=not file_exists,
        quoting=csv.QUOTE_MINIMAL,
    )


def main():
    args = parse_args()

    client = bigquery.Client(project=args.google_project)

    status_df = read_status(args.participant_status)

    required_cols = {
        "participant_id",
        "carrier_group",
    }
    missing = required_cols - set(status_df.columns)
    if missing:
        raise ValueError(
            f"Participant status file missing columns: {missing}. "
            f"Found columns: {list(status_df.columns)}"
        )

    status_df = status_df[
        status_df["carrier_group"].isin(["carrier", "non_carrier"])
    ].copy()

    status_df["participant_id"] = status_df["participant_id"].astype(str)

    if status_df.empty:
        pd.DataFrame(
            columns=[
                "participant_id",
                "carrier_group",
                "condition_concept_id",
                "condition_name",
                "first_condition_date",
                "last_condition_date",
                "n_condition_records",
            ]
        ).to_csv(args.output, sep="\t", index=False)
        return

    group_map = dict(
        zip(
            status_df["participant_id"],
            status_df["carrier_group"],
        )
    )

    participant_ids = status_df["participant_id"].drop_duplicates().tolist()

    if os.path.exists(args.output):
        os.remove(args.output)

    query = f"""
    SELECT
      CAST(co.person_id AS STRING) AS participant_id,
      co.condition_concept_id,
      c.concept_name AS condition_name,
      MIN(co.condition_start_date) AS first_condition_date,
      MAX(co.condition_start_date) AS last_condition_date,
      COUNT(*) AS n_condition_records
    FROM `{args.cdr_dataset}.condition_occurrence` AS co
    JOIN `{args.cdr_dataset}.concept` AS c
      ON co.condition_concept_id = c.concept_id
    WHERE CAST(co.person_id AS STRING) IN UNNEST(@person_ids)
      AND co.condition_concept_id IS NOT NULL
      AND co.condition_concept_id != 0
    GROUP BY
      participant_id,
      co.condition_concept_id,
      condition_name
    """

    total_batches = (len(participant_ids) + args.batch_size - 1) // args.batch_size

    for batch_i, batch_ids in enumerate(chunks(participant_ids, args.batch_size), start=1):
        print(
            f"Querying batch {batch_i:,}/{total_batches:,} "
            f"with {len(batch_ids):,} participants"
        )

        job_config = bigquery.QueryJobConfig(
            query_parameters=[
                bigquery.ArrayQueryParameter(
                    "person_ids",
                    "STRING",
                    batch_ids,
                )
            ]
        )

        batch_df = client.query(query, job_config=job_config).to_dataframe()

        if batch_df.empty:
            continue

        batch_df["participant_id"] = batch_df["participant_id"].astype(str)
        batch_df["carrier_group"] = batch_df["participant_id"].map(group_map)

        batch_df = batch_df[
            [
                "participant_id",
                "carrier_group",
                "condition_concept_id",
                "condition_name",
                "first_condition_date",
                "last_condition_date",
                "n_condition_records",
            ]
        ]

        append_df(args.output, batch_df)

        print(f"  wrote {len(batch_df):,} condition rows")

    if not os.path.exists(args.output):
        pd.DataFrame(
            columns=[
                "participant_id",
                "carrier_group",
                "condition_concept_id",
                "condition_name",
                "first_condition_date",
                "last_condition_date",
                "n_condition_records",
            ]
        ).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
