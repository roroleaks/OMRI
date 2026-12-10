#!/usr/bin/env python3
"""Compare a fresh pipeline run with the MOST RECENT preserved copy of each output (standard library only).

Each audit part preserved the outputs as they stood after that part; later parts changed some of them
(D2, D9-D12). This script therefore looks, for every output file of a fresh run, for its newest preserved
copy in this order:

    audit/remediation_outputs/after_remediation (R1 interval change)  >  audit/part6_outputs/phase3_D12  >  audit/part5_outputs  >  audit/part4_outputs  >  audit/part3_outputs
    >  audit/part2_outputs  >  audit/repaired_outputs

(audit/baseline_outputs holds the unmodified pre-audit run and is deliberately not used.)
Participant-level files, which are not committed, are checked against the SHA-256 hashes recorded in
audit/*/participant_level_files_NOT_COMMITTED.sha256.

Usage (from the repository root, after running Phases 1-3):
    python3 audit/check_against_preserved.py [--run-root .] [--tol 1e-9]
Exit status 0 only if every file with a preserved copy is identical (or numerically within --tol).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_outputs import compare_csv, sha  # noqa: E402

AUDIT = Path(__file__).resolve().parent
FOLDERS = ("NHANES_2021_2023_feasibility", "NHANES_2021_2023_phase2", "NHANES_2021_2023_phase3")
# (preserved directory, which run folder it mirrors), newest first
PRESERVED = [
    (AUDIT / "remediation_outputs" / "after_remediation" / "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase3"),
    (AUDIT / "remediation_outputs" / "after_remediation" / "NHANES_2021_2023_phase2", "NHANES_2021_2023_phase2"),
    (AUDIT / "part6_outputs" / "phase3_D12", "NHANES_2021_2023_phase3"),
    (AUDIT / "part5_outputs", "NHANES_2021_2023_phase3"),
    (AUDIT / "part4_outputs" / "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase3"),
    (AUDIT / "part3_outputs" / "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase3"),
    (AUDIT / "part2_outputs" / "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase3"),
    (AUDIT / "repaired_outputs" / "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase3"),
    (AUDIT / "repaired_outputs" / "NHANES_2021_2023_phase2", "NHANES_2021_2023_phase2"),
    (AUDIT / "repaired_outputs" / "NHANES_2021_2023_feasibility", "NHANES_2021_2023_feasibility"),
]
HASH_FILES = ["repaired_outputs", "part2_outputs", "part3_outputs"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, default=Path("."))
    ap.add_argument("--tol", type=float, default=1e-9)
    args = ap.parse_args()

    run_files = []
    for folder in FOLDERS:
        d = args.run_root / folder
        if not d.is_dir():
            print(f"missing run folder: {d} (run Phases 1-3 first)")
            return 1
        run_files += [p for p in d.rglob("*") if p.is_file() and p.suffix.lower() != ".xpt"]  # raw CDC inputs

    n_ok = n_bad = 0
    unmatched = []
    for p in sorted(run_files):
        folder = p.relative_to(args.run_root).parts[0]
        rel = p.relative_to(args.run_root / folder)
        ref = next((pd / rel for pd, f in PRESERVED if f == folder and (pd / rel).is_file()), None)
        if ref is None:
            unmatched.append(f"{folder}/{rel}")
            continue
        if sha(ref) == sha(p):
            n_ok += 1
            continue
        if p.suffix == ".csv":
            status, worst, where = compare_csv(ref, p)
            if status == "numeric" and worst <= args.tol:
                n_ok += 1
                continue
            detail = f"{status} max|diff|={worst:.3e} {where}" if not math.isnan(worst) else f"{status} {where}"
        else:
            detail = "DIFFERENT (non-CSV)"
        n_bad += 1
        print(f"{folder}/{rel}: {detail}  [reference {ref.relative_to(AUDIT.parent)}]")

    hash_bad = 0
    hashes = {}
    for h in HASH_FILES:
        f = AUDIT / h / "participant_level_files_NOT_COMMITTED.sha256"
        if f.is_file():
            for line in f.read_text().splitlines():
                if line.strip():
                    digest, name = line.split(None, 1)
                    hashes[name.strip()] = digest  # later parts overwrite earlier ones (newest wins)
    for name, digest in hashes.items():
        p = args.run_root / name
        if not p.is_file():
            print(f"participant-level file missing: {name}")
            hash_bad += 1
        elif sha(p) != digest:
            print(f"participant-level file differs from recorded SHA-256: {name}")
            hash_bad += 1
    unmatched = [u for u in unmatched if u not in hashes]

    print(f"files with a preserved copy: {n_ok + n_bad}; identical: {n_ok}; different: {n_bad}")
    print(f"participant-level files checked against recorded hashes: {len(hashes)}; mismatched: {hash_bad}")
    if unmatched:
        print(f"files with no preserved copy ({len(unmatched)}): " + ", ".join(unmatched))
    return 0 if (n_bad == 0 and hash_bad == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
