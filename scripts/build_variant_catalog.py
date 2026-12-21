#!/usr/bin/env python3
"""
Build variant catalog: unique variants with VEP + OncoKB annotations, carrier counts, frequency.
Matches the archive/variant_catalog.py logic.

Inputs:
  --calls: somatic_variants.chr*.csv.gz (per sample × variant from 2_filter.smk)
  --sites: chr*.vep.csv (per unique variant from 3_annotate.smk)

Output: variant_catalog.chr*.csv.gz
  - Columns: all columns from VEP CSV, plus:
    - n_carriers, n_filter_pass, n_somqc_pass, n_both_pass (counts from --calls)
    - carrier_freq, mean_altfrac, max_altfrac, mean_depth
  - One row per unique variant
"""

import argparse
import csv
import gzip
import sys


ADDED = [
    "n_carriers",
    "n_filter_pass",
    "n_somqc_pass",
    "n_both_pass",
    "carrier_freq",
    "mean_altfrac",
    "max_altfrac",
    "mean_depth",
]


def to_float(x):
    """Safe float conversion"""
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Build variant catalog with VEP + carrier counts"
    )
    p.add_argument("--calls", required=True, help="somatic_variants.chr*.csv.gz")
    p.add_argument("--sites", required=True, help="chr*.vep.csv (from 3_annotate.smk)")
    p.add_argument("--n-samples", type=int, required=True, help="Total number of samples")
    p.add_argument("-o", "--output", required=True, help="Output catalog CSV")
    a = p.parse_args(argv)

    # Aggregate statistics per variant from --calls
    # variant_id -> [n, filter_pass, somqc_pass, both, sum_af, n_af, max_af, sum_dp, n_dp]
    agg = {}

    print(f"Reading calls from {a.calls}...", file=sys.stderr)
    with gzip.open(a.calls, "rt") as fc:
        reader = csv.DictReader(fc, delimiter="\t")
        for row in reader:
            variant_id = row.get("variant_id")
            if not variant_id:
                continue

            s = agg.get(variant_id)
            if s is None:
                s = agg[variant_id] = [0, 0, 0, 0, 0.0, 0, None, 0.0, 0]

            # Count based on FILTER and SOMQC flags
            is_filter_pass = row.get("FILTER", ".") == "PASS"
            is_somqc_pass = row.get("SOMQC", ".") == "PASS"

            s[0] += 1  # n_carriers
            s[1] += is_filter_pass  # n_filter_pass
            s[2] += is_somqc_pass  # n_somqc_pass
            s[3] += is_filter_pass and is_somqc_pass  # n_both_pass

            # Accumulate AltFrac and Depth for mean/max
            altfrac = to_float(row.get("Sample.AltFrac"))
            depth = to_float(row.get("Sample.Depth"))

            if altfrac is not None:
                s[4] += altfrac
                s[5] += 1
                s[6] = altfrac if s[6] is None else max(s[6], altfrac)

            if depth is not None:
                s[7] += depth
                s[8] += 1

    print(f"Aggregated {len(agg)} variants from {a.calls}", file=sys.stderr)

    def get_added_cols(variant_id):
        """Get added columns for a variant"""
        s = agg.get(variant_id)
        if s is None:
            return dict.fromkeys(ADDED, 0) | {
                "carrier_freq": 0,
                "mean_altfrac": ".",
                "max_altfrac": ".",
                "mean_depth": ".",
            }

        return {
            "n_carriers": s[0],
            "n_filter_pass": s[1],
            "n_somqc_pass": s[2],
            "n_both_pass": s[3],
            "carrier_freq": f"{s[0] / a.n_samples:.3g}",
            "mean_altfrac": f"{s[4] / s[5]:.3f}" if s[5] else ".",
            "max_altfrac": f"{s[6]:.3f}" if s[6] is not None else ".",
            "mean_depth": f"{s[7] / s[8]:.1f}" if s[8] else ".",
        }

    # Read VEP sites CSV and add aggregated columns
    print(f"Reading VEP sites from {a.sites}...", file=sys.stderr)
    seen = set()

    with open(a.sites, newline="") as fs, gzip.open(a.output, "wt", newline="") as fo:
        reader = csv.DictReader(fs)

        # VEP CSV may have FILTER column; remove it since it's '.' for sites-only
        cols = [c for c in reader.fieldnames if c != "FILTER"]
        output_cols = cols + ADDED

        writer = csv.DictWriter(
            fo, fieldnames=output_cols, extrasaction="ignore", restval="."
        )
        writer.writeheader()

        for row in reader:
            variant_id = row.get("ID")
            if variant_id:
                seen.add(variant_id)

            # Merge VEP row with aggregated stats
            output_row = row.copy() | get_added_cols(variant_id)
            writer.writerow(output_row)

        # Write variants that have carriers but no VEP annotation (unannotated)
        n_unannot = 0
        for vid in sorted(agg.keys() - seen):
            # Try to reconstruct from variant_id (should be CHROM_POS_REF_ALT)
            try:
                parts = vid.rsplit("_", 3)
                if len(parts) == 4:
                    chrom, pos, ref, alt = parts
                    output_row = {
                        "Chr": chrom,
                        "Start": pos,
                        "REF": ref,
                        "ALT": alt,
                        "ID": vid,
                    } | get_added_cols(vid)
                    writer.writerow(output_row)
                    n_unannot += 1
            except Exception:
                pass

    print(
        f"Wrote {len(seen)} annotated variants + {n_unannot} unannotated to {a.output}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
