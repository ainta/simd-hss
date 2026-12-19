#!/usr/bin/env python3
"""Run only the preselected Boolean comparison on a dedicated Linux host."""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import os
from pathlib import Path
import platform
import shutil
import subprocess

from certificate import HERE, CAP, GATES, certify, digits, prod, require


def profiles():
    with (HERE/"profiles.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    cases = {x["id"]: x["arguments"] for x in rows}
    require(len(cases) == len(rows) and list(cases) ==
            ["bks","interval","ca","cb","paired","tensor","fixed","leveled","crt"], "profiles")
    return cases


def screen(name, b):
    q = prod(b.Q).bit_length()
    if name == "interval":
        # The original restricted-secret choice of Section 7.1.
        require((b.n,b.slots,q)==(8192,32,175), "Interval parameters")
    elif name in {"ca","cb","paired","tensor"}:
        # A width and dimension comparison only. The power-of-two
        # guidelines give no estimate for the powerful basis.
        require(b.n >= 8192 and q <= CAP[8192], "tensor dimension and width")
    else:
        require(q <= CAP[b.n], "ternary width")


def charges():
    result = []
    for name, cmd in profiles().items():
        b = certify(cmd)
        require(b.passes, f"{name} exceeds the whole-program error budget")
        screen(name, b)
        result.append(f"{name} {b.summary()} " +
                      " ".join(f"{k}={digits(e)}" for k, e in b.cuts.items()))
    return "\n".join(result)+"\n"


def schedule(rounds):
    # Reversal in alternating blocks of nine balances first and last
    # positions. Select the order before seeing any repetitions.
    cases = profiles()
    for i in range(rounds):
        keys = list(cases)
        k = i % len(keys)
        keys = keys[k:]+keys[:k]
        if (i//len(keys))%2:
            keys.reverse()
        for name in keys:
            yield i+1, name, cases[name]


def machine(cpu):
    data = [f"Logical processor {cpu}", platform.platform(),
            " ".join(f"{k}={os.environ[k]}" for k in ("GOMAXPROCS","GOGC","GOMEMLIMIT"))]
    lines = subprocess.check_output(["lscpu"], text=True).splitlines()
    wanted = ("Architecture:", "CPU(s):","Model name:", "Thread(s) per core:", "Core(s) per socket:",
              "Socket(s):", "Hypervisor vendor:", "Virtualization type:", "L1d cache:",
              "L2 cache:", "L3 cache:", "NUMA node(s):")
    data.extend(x for x in lines if x.startswith(wanted))
    for file, field in [("/etc/os-release","PRETTY_NAME="),("/proc/meminfo","MemTotal:"),
                        ("/proc/cpuinfo","flags")]:
        data.append(next(x for x in Path(file).read_text().splitlines() if x.startswith(field)))
    return "\n".join(data)+"\n"


def utc():
    return datetime.now(tz=timezone.utc).isoformat(timespec="microseconds")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bin",type=Path,help="output directory from build.sh")
    ap.add_argument("out",type=Path,help="new directory for evidence")
    ap.add_argument("--cpu",type=int,default=4)
    ap.add_argument("--rounds",type=int,default=20)
    args = ap.parse_args()
    os.environ.update(LC_ALL="C",GOMAXPROCS="1",GOGC="30",GOMEMLIMIT="36GiB")
    os.environ.pop("HSS_DISABLE_IFMA", None)
    os.sched_setaffinity(0,{args.cpu})
    exe = args.bin.resolve()/"boolean"
    require(sha256(exe.read_bytes()).hexdigest()+"  boolean" ==
            (args.bin/"build.txt").read_text().splitlines()[-1], "binary")
    subprocess.run(["sha256sum","--check","--quiet",str((args.bin/"overlay.sha256").resolve())],
                   cwd=HERE,check=True)
    bounds = charges()
    out = args.out
    out.mkdir()
    (out/"logs").mkdir()
    for name in ["overlay.sha256","build.txt"]:
        shutil.copyfile(args.bin/name,out/name)
    (out/"hardware.txt").write_text(machine(args.cpu))
    (out/"charges.txt").write_text(bounds)
    shutil.copyfile(HERE/"profiles.tsv",out/"profiles.tsv")
    with (out/"order.csv").open("w") as order:
        w = csv.writer(order,lineterminator="\n")
        w.writerow(["round","case","start_utc","end_utc"])
        for cycle, name, cmd in schedule(args.rounds):
            start = utc()
            path = out/"logs"/f"{name}-{cycle:02}.log"
            with path.open("xb") as f:
                subprocess.run([exe,"binary",*cmd.split()],stdout=f,check=True)
            end = utc()
            require(path.read_bytes().endswith(b" ok=1\n"),"in-process audit")
            w.writerow([cycle,name,start,end])
            order.flush()
            if name=="leveled" or cycle==1:
                print(end,cycle,name,flush=True)
    paths = sorted(p for p in out.rglob("*") if p.is_file())
    (out/"SHA256SUMS").write_text("".join(
        f"{sha256(path.read_bytes()).hexdigest()}  {path.relative_to(out)}\n" for path in paths))
    print(f"{args.rounds*len(profiles())} trials complete")


if __name__=="__main__":
    main()
