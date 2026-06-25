#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
import shutil
from glob import glob


def open_text(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode, encoding="utf-8")


def to_float(value):
    if value is None:
        return None
    text = str(value).strip()
    if text == "" or text.lower() == "nan":
        return None
    return float(text)


def discover_nominal_files(nominal_dir, study):
    pattern = os.path.join(nominal_dir, f"{study}.cis_qtl_pairs.*.txt.gz")
    files = glob(pattern)

    def sort_key(path):
        base = os.path.basename(path)
        chrom = base.split(".cis_qtl_pairs.", 1)[1].rsplit(".txt.gz", 1)[0]
        try:
            return (0, int(chrom))
        except ValueError:
            return (1, chrom)

    return sorted(files, key=sort_key)


def read_significant_egenes(summary_path, pheno_col, qval_col, threshold_col, fdr, missing_policy):
    egene_rows = []
    thresholds = {}
    skipped_missing_threshold = 0

    with open_text(summary_path, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {pheno_col, qval_col, threshold_col}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"File {summary_path} is missing required columns: {', '.join(sorted(missing))}"
            )

        for row in reader:
            qval = to_float(row.get(qval_col))
            if qval is None or qval > fdr:
                continue

            threshold = to_float(row.get(threshold_col))
            if threshold is None:
                if missing_policy == "error":
                    raise ValueError(
                        f"Missing {threshold_col} for significant eGene: {row.get(pheno_col, '')}"
                    )
                skipped_missing_threshold += 1
                continue

            row = dict(row)
            row["selected_qval_col"] = qval_col
            row["selected_qval_threshold"] = str(fdr)
            row["selected_threshold_col"] = threshold_col
            row["selected_threshold_value"] = str(threshold)
            egene_rows.append(row)
            thresholds[row[pheno_col]] = threshold

    return egene_rows, thresholds, skipped_missing_threshold


def extract_significant_eqtls(nominal_files, thresholds, pheno_col, pval_col):
    collected_rows = []
    fieldnames = None

    for file_path in nominal_files:
        print(f"Processing nominal file: {file_path}")
        with open_text(file_path, "rt") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if fieldnames is None:
                fieldnames = list(reader.fieldnames or [])

            required = {pheno_col, pval_col}
            missing = required.difference(reader.fieldnames or [])
            if missing:
                raise ValueError(
                    f"File {file_path} is missing required columns: {', '.join(sorted(missing))}"
                )

            if "selected_threshold_value" not in fieldnames:
                fieldnames.append("selected_threshold_value")

            for row in reader:
                pheno_id = row[pheno_col]
                threshold = thresholds.get(pheno_id)
                if threshold is None:
                    continue
                pval = to_float(row.get(pval_col))
                if pval is None or pval > threshold:
                    continue
                row = dict(row)
                row["selected_threshold_value"] = str(threshold)
                collected_rows.append(row)

    return collected_rows, fieldnames


def write_table(rows, fieldnames, output_path):
    with open(output_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    with open(output_path, "rb") as src, gzip.open(output_path + ".gz", "wb") as dst:
        shutil.copyfileobj(src, dst)


def main():
    parser = argparse.ArgumentParser(
        description="Extract significant eGenes and eQTLs directly from OmiGA cis_mt/bh output."
    )
    parser.add_argument(
        "--bh-summary",
        "-b",
        required=True,
        help="OmiGA cis_mt/bh summary file, e.g. cis_mt/bh/<study>.cis_mt.txt.gz",
    )
    parser.add_argument(
        "--nominal-dir",
        "-n",
        required=True,
        help="Directory containing OmiGA nominal files *.cis_qtl_pairs.<chrom>.txt.gz",
    )
    parser.add_argument(
        "--outdir",
        "-o",
        required=True,
        help="Output directory",
    )
    parser.add_argument(
        "--study",
        "-s",
        required=True,
        help="Study/tissue prefix, e.g. nucleus",
    )
    parser.add_argument(
        "--fdr",
        type=float,
        default=0.05,
        help="FDR threshold applied to qval_g1 (default: 0.05)",
    )
    parser.add_argument(
        "--pheno-col",
        default="pheno_id",
        help="Phenotype column name (default: pheno_id)",
    )
    parser.add_argument(
        "--qval-col",
        default="qval_g1",
        help="Q-value column used to define eGenes (default: qval_g1)",
    )
    parser.add_argument(
        "--threshold-col",
        default="pval_g1_threshold",
        help="Per-phenotype nominal threshold column in BH summary (default: pval_g1_threshold)",
    )
    parser.add_argument(
        "--pval-col",
        default="pval_g1",
        help="Nominal p-value column in cis_qtl_pairs files (default: pval_g1)",
    )
    parser.add_argument(
        "--missing-threshold-policy",
        choices=["error", "skip"],
        default="skip",
        help="How to handle significant eGenes with missing pval_g1_threshold in BH summary (default: skip)",
    )
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    print(f"Reading BH summary from: {args.bh_summary}")
    egene_rows, thresholds, skipped_missing_threshold = read_significant_egenes(
        summary_path=args.bh_summary,
        pheno_col=args.pheno_col,
        qval_col=args.qval_col,
        threshold_col=args.threshold_col,
        fdr=args.fdr,
        missing_policy=args.missing_threshold_policy,
    )

    print(f"Significant eGenes with usable thresholds: {len(egene_rows)}")
    if skipped_missing_threshold:
        print(
            f"Skipped significant eGenes with missing {args.threshold_col}: "
            f"{skipped_missing_threshold}"
        )

    egene_fieldnames = list(egene_rows[0].keys()) if egene_rows else [
        args.pheno_col,
        args.qval_col,
        args.threshold_col,
        "selected_qval_col",
        "selected_qval_threshold",
        "selected_threshold_col",
        "selected_threshold_value",
    ]
    egene_out = os.path.join(args.outdir, f"{args.study}.significant_eGenes.txt")
    write_table(egene_rows, egene_fieldnames, egene_out)
    print(f"Wrote significant eGenes to: {egene_out}")
    print(f"Wrote significant eGenes gzip to: {egene_out}.gz")

    nominal_files = discover_nominal_files(args.nominal_dir, args.study)
    if not nominal_files:
        raise FileNotFoundError(
            f"No nominal files found in {args.nominal_dir} for prefix {args.study}"
        )
    print(f"Found {len(nominal_files)} nominal files")

    eqtl_rows, eqtl_fieldnames = extract_significant_eqtls(
        nominal_files=nominal_files,
        thresholds=thresholds,
        pheno_col=args.pheno_col,
        pval_col=args.pval_col,
    )
    if eqtl_fieldnames is None:
        eqtl_fieldnames = [args.pheno_col, args.pval_col, "selected_threshold_value"]

    eqtl_out = os.path.join(args.outdir, f"{args.study}.significant_eQTLs.txt")
    write_table(eqtl_rows, eqtl_fieldnames, eqtl_out)
    print(f"Wrote significant eQTLs to: {eqtl_out}")
    print(f"Wrote significant eQTLs gzip to: {eqtl_out}.gz")
    print(f"Significant eQTL pairs: {len(eqtl_rows)}")


if __name__ == "__main__":
    main()
