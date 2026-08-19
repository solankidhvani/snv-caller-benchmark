#!/usr/bin/env python3
"""
Score each caller's normalized VCF against the truth-set VCF.

Usage:
    python scripts/score_calls.py \
        --truth tests/fixtures/truth.vcf \
        --calls mutect2=results/mutect2/calls.norm.vcf strelka2=results/strelka2/calls.norm.vcf \
        --out results/benchmark_summary.csv
"""
import argparse
import csv
from pathlib import Path


def load_vcf_variants(path):
    """Return a set of (chrom, pos, ref, alt) tuples from a (normalized) VCF."""
    variants = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            chrom, pos, _id, ref, alt = fields[:5]
            for a in alt.split(","):
                variants.add((chrom, int(pos), ref, a))
    return variants


def score(truth, calls):
    tp = len(truth & calls)
    fp = len(calls - truth)
    fn = len(truth - calls)
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "precision": precision, "recall": recall, "f1": f1}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--calls", nargs="+", required=True,
                     help="caller_name=path/to/calls.vcf, space separated")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    truth = load_vcf_variants(args.truth)

    rows = []
    for entry in args.calls:
        name, path = entry.split("=", 1)
        if not Path(path).exists():
            print(f"WARNING: {path} not found, skipping {name}")
            continue
        calls = load_vcf_variants(path)
        result = score(truth, calls)
        result["caller"] = name
        rows.append(result)
        print(f"{name}: precision={result['precision']:.3f} "
              f"recall={result['recall']:.3f} f1={result['f1']:.3f}")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["caller", "tp", "fp", "fn", "precision", "recall", "f1"])
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    print(f"\nWrote summary to {args.out}")


if __name__ == "__main__":
    main()
