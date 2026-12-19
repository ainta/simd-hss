#!/usr/bin/env python3
"""Supplementary C1 control with known roles for the two encrypted inputs."""

import argparse
from pathlib import Path

import measure

CASES = {
    "load-a": "ab assigned",
    "repeat-a": "ab tuned",
    "load-b": "ba assigned",
    "repeat-b": "ba tuned",
    "load-pair": "paired assigned",
}
SUITE = "assigned"


def register():
    measure.CASES.update(CASES)
    measure.SUITES[SUITE] = (20, list(CASES))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cpu", type=int, default=4)
    args = ap.parse_args()
    register()
    measure.run(args.binary.resolve(), args.out, [SUITE], args.cpu)
