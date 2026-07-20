#!/usr/bin/env python3

import argparse
import numpy as np
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--conditions", required=True)
    parser.add_argument("--participant-status", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--condition-output", required=True)
    parser.add_argument("--cohort-output", required=True)
    return parser.parse_args()


def read_tsv(path):
    if path.endswith(".gz") or path.endswith(".bgz"):
        return pd.read_csv(path, sep="\t", compression="gzip")
    return pd.read_csv(path, sep="\t")


def benjamini_hochberg(p_values):
    """
    Return BH-adjusted q-values/FDR values.
    NaNs are preserved.
    """
    p = np.asarray(p_values, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)

    valid = ~np.isnan(p)
    p_valid = p[valid]

    if len(p_valid) == 0:
        return q

    order = np.argsort(p_valid)
    ranked = p_valid[order]
    n = len(ranked)

    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)

    q_valid = np.empty_like(adjusted)
    q_valid[order] = adjusted

    q[valid] = q_valid

    return q


def fisher_exact_p_two_sided(a, b, c, d):
    """
    Two-sided Fisher exact p-value.

    If scipy is unavailable, returns NaN. The rest of the output still works.
    """
    try:
        from scipy.stats import fisher_exact
    except Exception:
        return np.nan

    try:
        _, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return float(p)
    except Exception:
        return np.nan


def main():
    args = parse_args()

    status = read_tsv(args.participant_status)
    conditions = read_tsv(args.conditions)

    status = status[status["carrier_group"].isin(["carrier", "non_carrier"])].copy()

    cohort_summary = (
        status.groupby("carrier_group")["participant_id"]
        .nunique()
        .reset_index(name="n_participants")
    )
    cohort_summary.insert(0, "gene_symbol", args.gene)
    cohort_summary.to_csv(args.cohort_output, sep="\t", index=False)

    n_carriers = status.loc[
        status["carrier_group"] == "carrier",
        "participant_id"
    ].nunique()

    n_noncarriers = status.loc[
        status["carrier_group"] == "non_carrier",
        "participant_id"
    ].nunique()

    output_columns = [
        "gene_symbol",
        "condition_concept_id",
        "condition_name",
        "carrier_count",
        "noncarrier_count",
        "carrier_total",
        "noncarrier_total",
        "carrier_proportion",
        "noncarrier_proportion",
        "proportion_difference",
        "risk_ratio",
        "odds_ratio_haldane",
        "log_odds_ratio_haldane",
        "log_or_se_haldane",
        "or_ci_lower_95_haldane",
        "or_ci_upper_95_haldane",
        "fisher_exact_p",
        "fdr_bh",
    ]

    if conditions.empty:
        pd.DataFrame(columns=output_columns).to_csv(
            args.condition_output,
            sep="\t",
            index=False,
        )
        return

    conditions = conditions[
        conditions["carrier_group"].isin(["carrier", "non_carrier"])
    ].copy()

    condition_counts = (
        conditions.groupby(
            ["condition_concept_id", "condition_name", "carrier_group"],
            dropna=False,
        )["participant_id"]
        .nunique()
        .reset_index(name="participant_count")
    )

    wide = (
        condition_counts.pivot_table(
            index=["condition_concept_id", "condition_name"],
            columns="carrier_group",
            values="participant_count",
            fill_value=0,
            aggfunc="sum",
        )
        .reset_index()
    )

    if "carrier" not in wide.columns:
        wide["carrier"] = 0

    if "non_carrier" not in wide.columns:
        wide["non_carrier"] = 0

    wide = wide.rename(
        columns={
            "carrier": "carrier_count",
            "non_carrier": "noncarrier_count",
        }
    )

    wide["carrier_count"] = wide["carrier_count"].astype(int)
    wide["noncarrier_count"] = wide["noncarrier_count"].astype(int)

    wide["carrier_total"] = int(n_carriers)
    wide["noncarrier_total"] = int(n_noncarriers)

    wide["carrier_proportion"] = np.where(
        wide["carrier_total"] > 0,
        wide["carrier_count"] / wide["carrier_total"],
        np.nan,
    )

    wide["noncarrier_proportion"] = np.where(
        wide["noncarrier_total"] > 0,
        wide["noncarrier_count"] / wide["noncarrier_total"],
        np.nan,
    )

    wide["proportion_difference"] = (
        wide["carrier_proportion"] - wide["noncarrier_proportion"]
    )

    wide["risk_ratio"] = np.where(
        wide["noncarrier_proportion"] > 0,
        wide["carrier_proportion"] / wide["noncarrier_proportion"],
        np.nan,
    )

    # 2x2 table:
    # a = carriers with condition
    # b = carriers without condition
    # c = non-carriers with condition
    # d = non-carriers without condition
    a_raw = wide["carrier_count"].astype(float)
    b_raw = (wide["carrier_total"] - wide["carrier_count"]).astype(float)
    c_raw = wide["noncarrier_count"].astype(float)
    d_raw = (wide["noncarrier_total"] - wide["noncarrier_count"]).astype(float)

    # Haldane-Anscombe correction for stable OR/CI when cells are zero.
    a = a_raw + 0.5
    b = b_raw + 0.5
    c = c_raw + 0.5
    d = d_raw + 0.5

    wide["odds_ratio_haldane"] = (a / b) / (c / d)
    wide["log_odds_ratio_haldane"] = np.log(wide["odds_ratio_haldane"])
    wide["log_or_se_haldane"] = np.sqrt((1 / a) + (1 / b) + (1 / c) + (1 / d))

    wide["or_ci_lower_95_haldane"] = np.exp(
        wide["log_odds_ratio_haldane"] - 1.96 * wide["log_or_se_haldane"]
    )

    wide["or_ci_upper_95_haldane"] = np.exp(
        wide["log_odds_ratio_haldane"] + 1.96 * wide["log_or_se_haldane"]
    )

    p_values = []
    for row in wide.itertuples(index=False):
        a0 = int(row.carrier_count)
        b0 = int(row.carrier_total - row.carrier_count)
        c0 = int(row.noncarrier_count)
        d0 = int(row.noncarrier_total - row.noncarrier_count)
        p_values.append(fisher_exact_p_two_sided(a0, b0, c0, d0))

    wide["fisher_exact_p"] = p_values
    wide["fdr_bh"] = benjamini_hochberg(wide["fisher_exact_p"].values)

    wide.insert(0, "gene_symbol", args.gene)

    # Keep every condition. Sort deterministically for automation:
    # highest carrier_count first, then condition_concept_id.
    wide = wide[output_columns].sort_values(
        ["carrier_count", "condition_concept_id"],
        ascending=[False, True],
    )

    wide.to_csv(args.condition_output, sep="\t", index=False)

    print(f"Wrote all-condition comparison file: {args.condition_output}")
    print(f"Wrote cohort summary file: {args.cohort_output}")

    if np.all(np.isnan(wide["fisher_exact_p"].values)):
        print(
            "Warning: scipy was not available, so fisher_exact_p and fdr_bh are NaN. "
            "Install scipy if p-values/FDR are required."
        )


if __name__ == "__main__":
    main()
