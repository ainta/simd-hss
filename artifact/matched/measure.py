#!/usr/bin/env python3
"""Serial, one-core benchmark. Each trial starts a new Go process.

Usage: python3 measure.py ./matched results-directory [suite ...]
Reusing a directory is allowed only with the same binary, CPU, and commands.
A failed trial stops the run and leaves a .partial file for diagnosis.
"""

import argparse
import csv
import datetime
import hashlib
import os
from pathlib import Path
import platform
import subprocess
import sys


# Names distinguish the paper's instruction graph from the alternate
# scalar-cut variant of Tensor, and bounded memory from terminal output.
CASES = {
    "first": "product -direct",
    "compact": "product",
    "restored": "product -engine dense -direct",
    "release": "product -direct -output-only",
    "c1a": "ab tuned",
    "c1b": "ba tuned",
    "c1pair": "paired tuned",
    "c2": "tensor tuned",
    "c1a-original": "ab aes",
    "c1b-original": "ba aes",
    "pair-original": "paired aes",
    "c2-original": "tensor aes",
    "interval-bit": "interval175 aes",
    "interval-signed": "interval aes",
    "again": "product -direct -engine single -again",
    "portable": "product -direct",
    "switches": "product -direct -min-switches",
    "reusable-input": "product -universal",
    "known-query": "compare -window 4",
    "public": "compare -window 4 -direct",
    "public-final": "compare -window 4 -direct -output-only",
    "private": "private -window 4 -direct",
    "private-compact": "private -window 4",
    "private-final": "private -window 4 -direct -output-only",
    "window1": "compare -window 1",
    "window2": "compare -window 2",
    "window3": "compare -window 3",
    "logarithmic": "log -logN 10",
}

SUITES = {
    "main": (20, ["first", "c1a", "restored", "c1b", "compact", "c1pair", "release", "c2"]),
    "controls": (5, ["c1a-original", "c1b-original", "pair-original", "c2-original",
                     "interval-bit", "interval-signed", "again", "portable", "switches", "reusable-input"]),
    "threshold": (5, ["known-query", "public", "public-final"]),
    "two-input": (3, ["private", "private-compact", "private-final"]),
    "scaling": (1, ["window1", "window2", "window3", "logarithmic"]),
}


def commands(suite):
    rounds, names = SUITES[suite]
    for i in range(rounds):
        # Rotate the starting case to distribute long term drift. No
        # adaptive stopping, sample trimming or priming process.
        for j in range(len(names)):
            name = names[(i+j) % len(names)]
            cmd = CASES[name].split()
            if cmd[0] in ("product", "compare", "private"):
                cmd += ["-logN", "16", "-audit"]
            yield f"{name}-{i+1:02}", name, cmd


def sha256(filename):
    return hashlib.sha256(Path(filename).read_bytes()).hexdigest()


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="milliseconds")


def run(binary, out, suites, cpu):
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, GOMAXPROCS="1", GOGC="30", GOMEMLIMIT="36GiB")
    signature = (f"sha256={sha256(binary)}\ncore={cpu}\nplatform={platform.system()} "
                 f"{platform.release()} {platform.machine()}\nGOMAXPROCS=1 GOGC=30 GOMEMLIMIT=36GiB\n")
    meta = out / "run.txt"
    if meta.exists() and meta.read_text() != signature:
        sys.exit("The output directory belongs to a different build or machine.")
    meta.write_text(signature)
    os.sched_setaffinity(0, {cpu})
    if os.sched_getaffinity(0) != {cpu}:
        sys.exit("CPU affinity was not applied.")
    with (out / "order.tsv").open("a+", newline="") as order:
        order.seek(0)
        done = {row[0]: row for row in csv.reader(order, delimiter="\t")}
        record = csv.writer(order, delimiter="\t", lineterminator="\n")
        for suite in suites:
            for label, name, command in commands(suite):
                dst = out / (label + ".log")
                tmp = dst.with_suffix(".partial")
                env["HSS_DISABLE_IFMA"] = str(int(name == "portable"))
                args = " ".join(command)
                if dst.exists() or label in done:
                    if (label not in done or not dst.exists() or
                            done[label][1:4] != [args, env["HSS_DISABLE_IFMA"], sha256(dst)]):
                        sys.exit(f"Inconsistent previous observation: {label}")
                    continue
                start = utc()
                with tmp.open("xb") as f:
                    subprocess.run([str(binary), *command], env=env, check=True, stdout=f, stderr=subprocess.STDOUT)
                end = utc()
                contents = tmp.read_text().splitlines()
                if not contents or not contents[-1].startswith("verified ") or not contents[-1].endswith(" ok=1"):
                    sys.exit(f"Missing verification in {label}")
                tmp.rename(dst)
                row = [label, args, env["HSS_DISABLE_IFMA"], sha256(dst), start, end]
                record.writerow(row)
                order.flush()
                done[label] = row
                print(end, label, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("suites", nargs="*", help=" ".join(SUITES))
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    suites = a.suites or list(SUITES)
    if set(suites) - set(SUITES):
        ap.error("unknown benchmark suite")
    run(a.binary.resolve(), a.out, suites, a.cpu)
