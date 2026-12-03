#!/usr/bin/env python3
"""Compare identical eigen benchmark configurations without conflating outcomes."""
import argparse
import csv
import math
import sys


KEY = ("backend", "workload", "n", "bits")
REQUIRED = set(KEY) | {"status", "median_ns", "mad_ns"}
STATUSES = {"SUCCESS", "INCONCLUSIVE"}


def read_results(path):
    with open(path, newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        if reader.fieldnames is None or not REQUIRED <= set(reader.fieldnames):
            raise ValueError(f"{path}: missing required CSV columns")
        profiled = "strategy" in reader.fieldnames
        rows = {}
        for row in reader:
            if None in row or any(row.get(field) is None for field in REQUIRED):
                raise ValueError(f"{path}:{reader.line_num}: malformed row")
            key = tuple(row[field] for field in KEY)
            if key in rows:
                raise ValueError(f"{path}: duplicate configuration {key}")
            if row["status"] not in STATUSES:
                raise ValueError(f"{path}: invalid outcome {row['status']}")
            median = float(row["median_ns"])
            mad = float(row["mad_ns"])
            if not math.isfinite(median) or median <= 0 or not math.isfinite(mad) or mad < 0:
                raise ValueError(f"{path}: invalid timing for {key}")
            rows[key] = (row["status"], median, mad, row.get("strategy", ""))
        if not rows:
            raise ValueError(f"{path}: no configurations")
    return rows, profiled


def compare(baseline, candidate, output):
    old, old_profiled = read_results(baseline)
    new, new_profiled = read_results(candidate)
    if old_profiled != new_profiled:
        raise ValueError("cannot compare profiled and unprofiled runs")
    if old.keys() != new.keys():
        raise ValueError(
            f"configuration mismatch: baseline-only {sorted(old.keys() - new.keys())}; "
            f"candidate-only {sorted(new.keys() - old.keys())}"
        )
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow([*KEY, "baseline_status", "candidate_status", "classification",
                     "baseline_median_ns", "candidate_median_ns",
                     "baseline_mad_ns", "candidate_mad_ns", "speedup",
                     "baseline_strategy", "candidate_strategy"])
    counts = dict.fromkeys(("comparable_success", "new_success",
                            "regression", "both_inconclusive"), 0)
    for key, (before, before_time, before_mad, before_strategy) in old.items():
        after, after_time, after_mad, after_strategy = new[key]
        if before == after == "SUCCESS":
            category = "comparable_success"
            speedup = f"{before_time / after_time:.6g}"
        elif after == "SUCCESS":
            category, speedup = "new_success", ""
        elif before == "SUCCESS":
            category, speedup = "regression", ""
        else:
            category, speedup = "both_inconclusive", ""
        counts[category] += 1
        writer.writerow([*key, before, after, category, before_time, after_time,
                         before_mad, after_mad, speedup, before_strategy, after_strategy])
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline")
    parser.add_argument("candidate")
    args = parser.parse_args()
    try:
        counts = compare(args.baseline, args.candidate, sys.stdout)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(2, f"{error}\n")
    print(", ".join(f"{key}={value}" for key, value in counts.items()), file=sys.stderr)
    return 1 if counts["regression"] else 0


if __name__ == "__main__":
    sys.exit(main())
