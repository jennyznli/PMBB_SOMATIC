#!/usr/bin/env python3
"""
Build sample QC table: collect per-sample metrics.

Output: sample_qc.tsv
  - Columns: sample_id, contamination, contamination_error, [QC_status]
  - One row per sample

Can be extended later with:
  - Coverage metrics (from mosdepth)
  - Batch information
  - Sex check results
"""

import argparse
import sys
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description="Build sample QC table")
    p.add_argument("--contamination", required=True, help="Contamination table from mutect2")
    p.add_argument("--samples", required=True, help="Comma-separated list of sample IDs")
    p.add_argument("-o", "--output", required=True, help="Output QC table")
    return p.parse_args()


def main():
    args = parse_args()
    samples = [s.strip() for s in args.samples.split(",")]

    # Load contamination table
    print(f"Loading contamination from {args.contamination}...", file=sys.stderr)
    contamination_df = pd.read_csv(args.contamination, sep="\t")

    # Ensure sample_id column exists
    if "sample_id" not in contamination_df.columns:
        print("Warning: 'sample_id' column not found in contamination table", file=sys.stderr)
        # Try to infer it from first column
        contamination_df.rename(columns={contamination_df.columns[0]: "sample_id"}, inplace=True)

    # Build QC table with just contamination for now
    qc_rows = []
    for sample_id in samples:
        row_data = {"sample_id": sample_id}

        # Look up in contamination table
        cont_row = contamination_df[contamination_df["sample_id"] == sample_id]
        if not cont_row.empty:
            cont_row = cont_row.iloc[0]
            row_data["contamination"] = cont_row.get("contamination", None)
            row_data["contamination_error"] = cont_row.get("contamination_error", None)
        else:
            row_data["contamination"] = None
            row_data["contamination_error"] = None

        # TODO: Add more QC columns as they become available
        # - coverage metrics (mean_depth, pct_20x, pct_50x, etc)
        # - sex check (expected vs observed)
        # - batch
        # - qc_status (PASS/FAIL)

        qc_rows.append(row_data)

    qc_df = pd.DataFrame(qc_rows)

    # Write output
    print(f"Writing QC table for {len(qc_df)} samples to {args.output}...", file=sys.stderr)
    qc_df.to_csv(args.output, sep="\t", index=False)
    print(f"Done", file=sys.stderr)


if __name__ == "__main__":
    main()
