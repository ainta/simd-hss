#!/usr/bin/env python3
"""Build a self-contained local viewer. No JavaScript or Python packages needed."""

import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "aws-20261218"
TEMPLATE = HERE / "explorer.html.in"
OUTPUT = DATA / "explorer.html"

COLUMNS = [
    "slots",
    "trials",
    "n",
    "p_bits",
    "q_bits",
    "t_bits",
    "certified_bits",
    "switches",
    "mul_switches",
    "program_us",
    "program_us_min",
    "program_us_max",
    "program_s",
    "eval_us",
    "prep_us",
    "release_us",
    "common_us",
    "mul_us",
    "mul_us_min",
    "mul_us_max",
    "mul_ready_us",
    "mul_ready_us_min",
    "mul_ready_us_max",
    "client_us",
    "setup_s",
    "setup_us",
    "fresh_cpu_us",
    "fresh_B_slot",
    "public_bytes",
    "unit_bytes",
    "input_B_slot",
    "peak_kib",
    "base_products",
]


def export(rows):
    observations = {}
    for r in rows:
        entry = {}
        for k in COLUMNS:
            if not r.get(k):
                continue
            v = float(r[k])
            entry[k] = int(v) if v.is_integer() else round(v, 9)
        observations[r["case"]] = entry
    data = json.dumps(observations, separators=(",", ":"), allow_nan=False)
    template = TEMPLATE.read_text()
    if template.count("@@DATA@@") != 1 or "<" in data:
        raise ValueError("Unexpected template or data")
    return template.replace("@@DATA@@", data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with (DATA / "summary.csv").open(newline="") as source:
        html = export(list(csv.DictReader(source)))
    if args.write:
        OUTPUT.write_text(html)
    if OUTPUT.read_text() != html:
        raise SystemExit("Run explore.py --write to refresh the viewer after checking report.py.")
    print("Verified embedded observations for the offline viewer")


if __name__ == "__main__":
    main()
