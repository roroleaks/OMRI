#!/usr/bin/env python3
"""Download every NHANES file the OMRI pipeline needs and verify it against the audit checksums.

Files land where the phase scripts expect them:
  NHANES_2021_2023_feasibility/xpt/   (August 2021-August 2023, *_L files)
  NHANES_2017_2020_ext/xpt/           (2017-March 2020 pre-pandemic, P_* files)

A checksum mismatch is reported, not fatal: CDC occasionally re-releases files, in which case
results may differ slightly from audit/baseline_outputs.

FASTQX (fasting time) and RHQ (reproductive health) are used only by the data-quality audit
(audit/part6_data_quality.py), not by the analysis pipeline.
"""
from __future__ import annotations

import hashlib
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SETS = {
    "NHANES_2021_2023_feasibility/xpt": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/",
        ["BMX_L", "DEMO_L", "GHB_L", "GLU_L", "INS_L", "HDL_L", "TRIGLY_L", "BPXO_L", "BPQ_L", "DIQ_L",
         "FASTQX_L", "RHQ_L"]),
    "NHANES_2017_2020_ext/xpt": ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/",
        ["P_BMX", "P_DEMO", "P_GHB", "P_GLU", "P_INS", "P_HDL", "P_TRIGLY", "P_BPXO", "P_BPQ", "P_DIQ",
         "P_FASTQX", "P_RHQ"]),
}


def main() -> int:
    expected = {}
    sums = ROOT / "audit" / "nhanes_xpt_sha256.txt"
    if sums.exists():
        for line in sums.read_text().splitlines():
            digest, rel = line.split(maxsplit=1)
            expected[rel.strip()] = digest
    mismatches = 0
    for folder, (base, names) in SETS.items():
        out = Path(folder)
        out.mkdir(parents=True, exist_ok=True)
        for name in names:
            path = out / f"{name}.xpt"
            if not path.exists():
                req = urllib.request.Request(base + path.name, headers={"User-Agent": "omri-pipeline"})
                with urllib.request.urlopen(req, timeout=180) as resp:
                    path.write_bytes(resp.read())
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            ref = expected.get(f"{folder}/{path.name}")
            status = "ok" if ref == digest else ("NO REFERENCE" if ref is None else "CHECKSUM DIFFERS from audit copy")
            mismatches += status != "ok"
            print(f"{folder}/{path.name}: {status}")
    return 0 if mismatches == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
