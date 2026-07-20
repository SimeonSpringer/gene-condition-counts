#!/usr/bin/env python3

"""
Temporary smoke test using variant_data only.

This validates that:
  - the variant exists
  - carrier extraction works
  - the current Hail/Spark app can read variant_data

It does NOT produce confirmed non-carriers.
"""

import argparse
import hail as hl


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--google-project", required=True)
    parser.add_argument("--variant-data-path", default="gs://vwb-aou-datasets-controlled/v8/wgs/short_read/snpindel/vds/hail.vds/variant_data")
    parser.add_argument("--contig", default="chr11")
    parser.add_argument("--position", type=int, default=88294041)
    parser.add_argument("--ref", default="T")
    parser.add_argument("--alt", default="C")
    parser.add_argument("--reference-genome", default="GRCh38")
    args = parser.parse_args()

    hl.init(
        gcs_requester_pays_configuration=args.google_project,
        idempotent=True,
    )
    hl.default_reference(args.reference_genome)

    mt = hl.read_matrix_table(args.variant_data_path)

    interval = hl.parse_locus_interval(
        f"{args.contig}:{args.position}-{args.position}",
        reference_genome=args.reference_genome,
    )

    mt = hl.filter_intervals(mt, [interval])

    mt = mt.filter_rows(
        (mt.locus.contig == args.contig) &
        (mt.locus.position == args.position) &
        (mt.alleles[0] == args.ref) &
        (mt.alleles[1] == args.alt)
    )

    print("MatrixTable count:")
    print(mt.count())

    carrier_entries = mt.entries().filter(
        hl.is_defined(mt.LGT) & mt.LGT.is_non_ref()
    )

    print("Carrier entries:")
    print(carrier_entries.count())

    hl.stop()


if __name__ == "__main__":
    main()
