#!/usr/bin/env python3

import argparse
import pandas as pd
import hail as hl


def parse_bool(value):
    if isinstance(value, bool):
        return value

    value = str(value).strip().lower()

    if value in {"true", "t", "1", "yes", "y"}:
        return True

    if value in {"false", "f", "0", "no", "n"}:
        return False

    raise argparse.ArgumentTypeError(
        f"Expected boolean value, got: {value}"
    )


def normalize_vid(vid: str) -> str:
    """Use the GRCh38 'chr' contig form, e.g. 11-123-A-G -> chr11-123-A-G.
    The AoU VAT writes vid without 'chr'; the VDS loci use 'chr'."""
    vid = str(vid).strip()
    return vid if vid.startswith("chr") else "chr" + vid


def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument("--gene", required=True)
    parser.add_argument("--vds-path", required=True)
    parser.add_argument("--vat-path", required=True)
    parser.add_argument("--intervals", required=True)
    parser.add_argument("--reference-genome", default="GRCh38")
    parser.add_argument("--coding-terms", required=True)
    parser.add_argument("--min-call-fraction", type=float, default=0.95)
    parser.add_argument("--google-project", required=True)

    parser.add_argument(
        "--variant-list",
        default=None,
        help=(
            "Optional TSV/CSV file of specific variants to analyze. "
            "Must contain either a 'vid' column or contig/position/ref/alt columns."
        ),
    )

    parser.add_argument(
        "--require-coding",
        type=parse_bool,
        default=True,
        help=(
            "If true, require selected variants to have VAT coding consequences "
            "for the requested gene. If false, requested variants are allowed "
            "even if they do not have coding VAT consequences."
        ),
    )

    parser.add_argument("--variants-output", required=True)
    parser.add_argument("--status-output", required=True)

    return parser.parse_args()


def make_hail_intervals(intervals_tsv: str, reference_genome: str):
    df = pd.read_csv(intervals_tsv, sep="\t")

    required = {"contig", "start", "end"}
    missing = required - set(df.columns)

    if missing:
        raise ValueError(f"Interval file missing required columns: {missing}")

    intervals = []

    for row in df.itertuples(index=False):
        contig = str(row.contig)
        start = int(row.start)
        end = int(row.end)

        interval_string = f"{contig}:{start}-{end}"

        intervals.append(
            hl.parse_locus_interval(
                interval_string,
                reference_genome=reference_genome,
            )
        )

    if not intervals:
        raise ValueError("No intervals were loaded.")

    return intervals


def read_variant_list_as_vids(path: str):
    if path.startswith("file://"):
        path = path.replace("file://", "", 1)

    if path.startswith("gs://"):
        raise ValueError(
            "For variant-list interval prefiltering, use a local staged variant-list file. "
            "Nextflow should stage the file locally before calling this script."
        )

    try:
        df = pd.read_csv(path, sep="\t", dtype=str)
    except Exception:
        df = pd.read_csv(path, sep=",", dtype=str)

    df.columns = [str(c).strip().lstrip("\ufeff") for c in df.columns]

    if "vid" in df.columns:
        vids = df["vid"].dropna().astype(str).str.strip().tolist()
    else:
        required = {"contig", "position", "ref", "alt"}
        missing = required - set(df.columns)

        if missing:
            raw_lines = []
            with open(path, "r") as handle:
                for line in handle:
                    line = line.strip()
                    if not line:
                        continue
                    raw_lines.append(line)

            if raw_lines and raw_lines[0].lower() == "vid":
                raw_lines = raw_lines[1:]

            if raw_lines and all("-" in x for x in raw_lines):
                vids = raw_lines
            else:
                raise ValueError(
                    "Variant list must contain either a 'vid' column or columns "
                    f"{required}. Missing: {missing}. Found columns: {list(df.columns)}"
                )
        else:
            vids = (
                df["contig"].astype(str).str.strip() + "-" +
                df["position"].astype(str).str.strip() + "-" +
                df["ref"].astype(str).str.strip() + "-" +
                df["alt"].astype(str).str.strip()
            ).tolist()

    vids = sorted(set(normalize_vid(v) for v in vids if str(v).strip()))

    if not vids:
        raise ValueError(f"No variants found in variant list: {path}")

    return vids


def make_hail_intervals_from_vids(vids, reference_genome: str):
    intervals = []

    for vid in vids:
        parts = vid.split("-")
        if len(parts) < 4:
            raise ValueError(f"Could not parse vid: {vid}")

        contig = parts[0]
        position = int(parts[1])

        # Use a small padded interval because exact single-base VDS intervals
        # can return zero rows depending on interval parsing/boundary behavior.
        # We still exact-filter by vid downstream.
        start = max(1, position - 1)
        end = position + 1
        interval_string = f"{contig}:{start}-{end}"

        intervals.append(
            hl.parse_locus_interval(
                interval_string,
                reference_genome=reference_genome,
            )
        )

    return intervals


def import_variant_list(path: str):
    if path.startswith("file://"):
        path = path.replace("file://", "", 1)

    if path.startswith("gs://"):
        variants = hl.import_table(
            path,
            impute=True,
            force=True,
            delimiter="\t",
            missing="",
        )

        row_fields = set(variants.row)

        if "vid" in row_fields:
            v = hl.str(variants.vid).strip()
            variants = variants.annotate(
                vid=hl.if_else(v.startswith("chr"), v, "chr" + v)
            )
        else:
            required = {"contig", "position", "ref", "alt"}
            missing = required - row_fields

            if missing:
                raise ValueError(
                    "Variant list must contain either a 'vid' column or columns "
                    f"{required}. Missing: {missing}. Found columns: {row_fields}"
                )

            variants = variants.annotate(
                contig=hl.str(variants.contig),
                position=hl.int32(variants.position),
                ref=hl.str(variants.ref),
                alt=hl.str(variants.alt),
            )

            variants = variants.annotate(
                vid=(
                    variants.contig + "-" +
                    hl.str(variants.position) + "-" +
                    variants.ref + "-" +
                    variants.alt
                )
            )

        return variants.key_by("vid")

    try:
        df = pd.read_csv(path, sep="\t", dtype=str)
    except Exception:
        df = pd.read_csv(path, sep=",", dtype=str)

    df.columns = [str(c).strip().lstrip("\ufeff") for c in df.columns]

    print(f"Variant-list columns detected: {list(df.columns)}")

    if "vid" in df.columns:
        vids = df["vid"].dropna().astype(str).str.strip().tolist()

    else:
        required = {"contig", "position", "ref", "alt"}
        missing = required - set(df.columns)

        if missing:
            raw_lines = []
            with open(path, "r") as handle:
                for line in handle:
                    line = line.strip()
                    if not line:
                        continue
                    raw_lines.append(line)

            if raw_lines and raw_lines[0].lower() == "vid":
                raw_lines = raw_lines[1:]

            if raw_lines and all("-" in x for x in raw_lines):
                vids = raw_lines
            else:
                raise ValueError(
                    "Variant list must contain either a 'vid' column or columns "
                    f"{required}. Missing: {missing}. Found columns: {list(df.columns)}"
                )

        else:
            vids = (
                df["contig"].astype(str).str.strip() + "-" +
                df["position"].astype(str).str.strip() + "-" +
                df["ref"].astype(str).str.strip() + "-" +
                df["alt"].astype(str).str.strip()
            ).tolist()

    vids = sorted(set(normalize_vid(v) for v in vids if str(v).strip()))

    if not vids:
        raise ValueError(f"No variants found in variant list: {path}")

    print(f"Loaded {len(vids)} requested variant(s): {vids[:5]}")

    rows = [{"vid": v} for v in vids]

    ht = hl.Table.parallelize(
        rows,
        schema=hl.tstruct(vid=hl.tstr),
    )

    return ht.key_by("vid")


def import_and_prepare_vat(
    vat_path: str,
    gene: str,
    coding_terms,
    require_coding: bool,
):
    vat = hl.import_table(
        vat_path,
        force_bgz=True,
        impute=False,
        types={
            "vid": hl.tstr,
            "contig": hl.tstr,
            "position": hl.tint32,
            "ref_allele": hl.tstr,
            "alt_allele": hl.tstr,
            "gene_symbol": hl.tstr,
            "consequence": hl.tstr,
            "transcript": hl.tstr,
        },
    )

    if require_coding:
        coding_set = hl.literal(set(coding_terms))

        # consequence can hold several terms, e.g.
        # "missense_variant,splice_region_variant": match if any term is listed.
        vat = vat.filter(
            (vat.gene_symbol == gene) &
            hl.any(
                lambda c: coding_set.contains(c.strip()),
                vat.consequence.split(","),
            )
        )

    else:
        vat = vat.filter(vat.gene_symbol == gene)

    # The VAT's own vid has no "chr" prefix (e.g. 1-10049-T-TAACCCA), while
    # the VDS contigs do. Build the join key in the VDS form from the
    # contig/position/ref/alt columns so the two always line up.
    contig_chr = hl.if_else(
        vat.contig.startswith("chr"), vat.contig, "chr" + vat.contig
    )
    vat = vat.annotate(
        vid=contig_chr + "-" + hl.str(vat.position) + "-" +
            vat.ref_allele + "-" + vat.alt_allele
    )

    vat = (
        vat.group_by(vat.vid)
           .aggregate(
               gene_symbols=hl.agg.collect_as_set(vat.gene_symbol),
               consequences=hl.agg.collect_as_set(vat.consequence),
               transcripts=hl.agg.collect_as_set(vat.transcript),
               contig=hl.agg.take(vat.contig, 1)[0],
               position=hl.agg.take(vat.position, 1)[0],
               ref_allele=hl.agg.take(vat.ref_allele, 1)[0],
               alt_allele=hl.agg.take(vat.alt_allele, 1)[0],
           )
    )

    vat = vat.key_by("vid")

    return vat


def export_empty_outputs(args):
    variants_schema = hl.Table.parallelize(
        [],
        hl.tstruct(
            gene_symbol=hl.tstr,
            contig=hl.tstr,
            position=hl.tint32,
            ref=hl.tstr,
            alt=hl.tstr,
            vid=hl.tstr,
            requested_variant=hl.tbool,
            vat_annotated=hl.tbool,
            gene_symbols=hl.tset(hl.tstr),
            consequences=hl.tset(hl.tstr),
            transcripts=hl.tset(hl.tstr),
        ),
    )

    variants_schema.export(args.variants_output)

    status_schema = hl.Table.parallelize(
        [],
        hl.tstruct(
            participant_id=hl.tstr,
            gene_symbol=hl.tstr,
            n_selected_variants=hl.tint64,
            n_called_selected_variants=hl.tint64,
            n_carrier_selected_variants=hl.tint64,
            call_fraction=hl.tfloat64,
            carrier_group=hl.tstr,
        ),
    )

    status_schema.export(args.status_output)


def main():
    args = parse_args()

    coding_terms = [
        x.strip()
        for x in args.coding_terms.split(",")
        if x.strip()
    ]

    hl.init(
        gcs_requester_pays_configuration=args.google_project,
        idempotent=True,
    )
    hl.default_reference(args.reference_genome)

    if args.variant_list:
        requested_vids_for_intervals = read_variant_list_as_vids(args.variant_list)
        print(f"Using variant-list intervals for VDS prefilter: {requested_vids_for_intervals[:5]}")
        filter_intervals = make_hail_intervals_from_vids(
            requested_vids_for_intervals,
            args.reference_genome,
        )
    else:
        filter_intervals = make_hail_intervals(
            args.intervals,
            args.reference_genome,
        )

    vds = hl.vds.read_vds(args.vds_path)

    vds = hl.vds.filter_intervals(
        vds,
        filter_intervals,
        keep=True,
    )

    # The AoU VDS is not split: one row can hold several alternate alleles.
    # Split to one row per alt allele (minimal representation) so each row's
    # vid matches the VAT and carrier status is per allele. Rows whose
    # position changes under minimal representation are dropped (as in the
    # AoU VDS tutorial).
    vds = hl.vds.split_multi(vds, filter_changed_loci=True)

    mt = hl.vds.to_dense_mt(vds)

    # split_multi turns LGT into GT; fall back to LGT if it is still there.
    call_field = "GT" if "GT" in mt.entry else "LGT"
    print(f"Genotype field used: {call_field}")
    mt = mt.annotate_entries(_call=mt[call_field])

    mt = mt.annotate_rows(
        vid=(
            mt.locus.contig + "-" +
            hl.str(mt.locus.position) + "-" +
            mt.alleles[0] + "-" +
            mt.alleles[1]
        )
    )

    if args.variant_list:
        requested_variants = import_variant_list(args.variant_list)

        mt = mt.annotate_rows(
            requested_variant=requested_variants[mt.vid]
        )

        mt = mt.filter_rows(
            hl.is_defined(mt.requested_variant)
        )

    else:
        mt = mt.annotate_rows(
            requested_variant=hl.missing(hl.tstruct())
        )

    vat_struct_type = hl.tstruct(
        gene_symbols=hl.tset(hl.tstr),
        consequences=hl.tset(hl.tstr),
        transcripts=hl.tset(hl.tstr),
        contig=hl.tstr,
        position=hl.tint32,
        ref_allele=hl.tstr,
        alt_allele=hl.tstr,
    )

    if args.variant_list and not args.require_coding:
        mt = mt.annotate_rows(
            vat=hl.missing(vat_struct_type)
        )

    else:
        vat = import_and_prepare_vat(
            vat_path=args.vat_path,
            gene=args.gene,
            coding_terms=coding_terms,
            require_coding=args.require_coding,
        )

        mt = mt.annotate_rows(
            vat=vat[mt.vid]
        )

        mt = mt.filter_rows(hl.is_defined(mt.vat))

    n_selected_variants = mt.count_rows()

    print(f"Gene: {args.gene}")
    print(f"Variant list supplied: {args.variant_list is not None}")
    print(f"Require coding: {args.require_coding}")
    print(f"Selected variants after filters: {n_selected_variants}")

    if n_selected_variants == 0:
        export_empty_outputs(args)
        hl.stop()
        return

    rows = mt.rows()

    variant_rows = rows.select(
        gene_symbol=hl.str(args.gene),
        contig=rows.locus.contig,
        position=rows.locus.position,
        ref=rows.alleles[0],
        alt=rows.alleles[1],
        vid=rows.vid,
        requested_variant=hl.is_defined(rows.requested_variant),
        vat_annotated=hl.is_defined(rows.vat),
        gene_symbols=hl.if_else(
            hl.is_defined(rows.vat),
            rows.vat.gene_symbols,
            hl.empty_set(hl.tstr),
        ),
        consequences=hl.if_else(
            hl.is_defined(rows.vat),
            rows.vat.consequences,
            hl.empty_set(hl.tstr),
        ),
        transcripts=hl.if_else(
            hl.is_defined(rows.vat),
            rows.vat.transcripts,
            hl.empty_set(hl.tstr),
        ),
    )

    variant_rows.export(args.variants_output)

    mt = mt.annotate_cols(
        n_selected_variants=hl.int64(n_selected_variants),
        n_called_selected_variants=hl.agg.count_where(
            hl.is_defined(mt._call)
        ),
        n_carrier_selected_variants=hl.agg.count_where(
            hl.is_defined(mt._call) & mt._call.is_non_ref()
        ),
    )

    mt = mt.annotate_cols(
        call_fraction=hl.if_else(
            mt.n_selected_variants > 0,
            hl.float64(mt.n_called_selected_variants) /
            hl.float64(mt.n_selected_variants),
            hl.float64(0.0),
        )
    )

    mt = mt.annotate_cols(
        carrier_group=hl.if_else(
            mt.n_carrier_selected_variants > 0,
            "carrier",
            hl.if_else(
                mt.call_fraction >= args.min_call_fraction,
                "non_carrier",
                "missing",
            ),
        )
    )

    cols = mt.cols()

    status = cols.select(
        participant_id=cols.s,
        gene_symbol=hl.str(args.gene),
        n_selected_variants=cols.n_selected_variants,
        n_called_selected_variants=cols.n_called_selected_variants,
        n_carrier_selected_variants=cols.n_carrier_selected_variants,
        call_fraction=cols.call_fraction,
        carrier_group=cols.carrier_group,
    )

    status_counts = (
        status.group_by(status.carrier_group)
        .aggregate(n=hl.agg.count())
    )
    status_counts.show()

    status.export(args.status_output)

    hl.stop()


if __name__ == "__main__":
    main()
