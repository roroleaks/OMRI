#!/usr/bin/env python3
"""Compare a fresh pipeline run against a reference output tree (standard library only).

For every file in REFERENCE that also exists in CANDIDATE:
  * identical bytes                          -> "identical"
  * CSV with the same shape and text cells   -> "numeric" with the largest absolute difference
  * anything else                            -> "DIFFERENT"
Files present on only one side are listed too.

Usage:
  python3 audit/compare_outputs.py REFERENCE_DIR CANDIDATE_DIR [--tol 1e-9] [--out report.csv]
Exit status is 1 if any file is missing, different, or differs numerically by more than --tol.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import math
import sys
from pathlib import Path


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def as_float(s: str):
    try:
        v = float(s)
    except ValueError:
        return None
    return v


def compare_csv(a: Path, b: Path) -> tuple[str, float, str]:
    ra = list(csv.reader(io.StringIO(a.read_text())))
    rb = list(csv.reader(io.StringIO(b.read_text())))
    if len(ra) != len(rb) or any(len(x) != len(y) for x, y in zip(ra, rb)):
        ca, cb = (len(ra[0]) if ra else 0), (len(rb[0]) if rb else 0)
        return "DIFFERENT", math.nan, f"shape {len(ra)}x{ca} vs {len(rb)}x{cb} (rows x columns)"
    worst, where = 0.0, ""
    for i, (x, y) in enumerate(zip(ra, rb)):
        for j, (u, v) in enumerate(zip(x, y)):
            if u == v:
                continue
            fu, fv = as_float(u), as_float(v)
            if fu is None or fv is None:
                return "DIFFERENT", math.nan, f"text cell row {i} col {j}: {u[:40]!r} vs {v[:40]!r}"
            if math.isnan(fu) and math.isnan(fv):
                continue
            d = abs(fu - fv)
            if d > worst:
                worst, where = d, f"row {i} col {ra[0][j] if ra else j}"
    return "numeric", worst, where


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("reference", type=Path)
    ap.add_argument("candidate", type=Path)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()

    ref = {p.relative_to(args.reference) for p in args.reference.rglob("*") if p.is_file()}
    cand = {p.relative_to(args.candidate) for p in args.candidate.rglob("*") if p.is_file()}
    rows = []
    for rel in sorted(ref | cand, key=str):
        a, b = args.reference / rel, args.candidate / rel
        if rel not in cand:
            rows.append((str(rel), "MISSING in candidate", "", ""))
            continue
        if rel not in ref:
            rows.append((str(rel), "only in candidate", "", ""))
            continue
        if sha(a) == sha(b):
            rows.append((str(rel), "identical", "0", ""))
        elif rel.suffix == ".csv":
            status, worst, where = compare_csv(a, b)
            if status == "numeric" and worst > args.tol:
                status = "NUMERIC > tol"
            rows.append((str(rel), status, f"{worst:.3e}" if not math.isnan(worst) else "", where))
        else:
            rows.append((str(rel), "DIFFERENT", "", "binary or non-CSV file"))

    bad = [r for r in rows if r[1] not in ("identical", "numeric", "only in candidate")]
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["file", "status", "max_abs_diff", "detail"])
            w.writerows(rows)
    counts: dict[str, int] = {}
    for r in rows:
        counts[r[1]] = counts.get(r[1], 0) + 1
    for r in rows:
        if r[1] != "identical":
            print(f"{r[1]:22} {r[0]}  {r[2]} {r[3]}")
    print(f"{len(rows)} files: " + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
