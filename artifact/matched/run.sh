#!/usr/bin/env bash
# This script runs locally on a Linux host. It makes no cloud API calls.
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C GOMAXPROCS=1 GOGC=30 GOMEMLIMIT=36GiB
cpu=${CORE:-4}
out=${1:-observations}
test ! -e "$out" || { echo "Choose an unused output directory" >&2; exit 1; }
sha256sum --check inputs.sha256
taskset -c "$cpu" true
mkdir -p "$out"
cp build.txt source.sha256 inputs.sha256 "$out/"
{
  echo "Logical processor $cpu"
  echo "GOMAXPROCS=$GOMAXPROCS GOGC=$GOGC GOMEMLIMIT=$GOMEMLIMIT"
  uname -srm
  grep '^PRETTY_NAME=' /etc/os-release
  lscpu | grep -E '^(Architecture:|CPU\(s\):|On-line CPU|Model name:|Thread\(s\)|Core\(s\)|Socket\(s\)|Hypervisor vendor:|Virtualization type:|L[123].*cache:|NUMA node\(s\):)'
  lscpu -e=CPU,SOCKET,CORE,NODE | awk -v id="$cpu" 'NR==1||$1==id'
  grep '^MemTotal:' /proc/meminfo
  grep -m1 '^flags' /proc/cpuinfo
} > "$out/hardware.txt"
# One short self-test, no protocol-specific warm-up at full parameters.
taskset -c "$cpu" ./matched small > "$out/smoke.log"
grep -q 'ok=1$' "$out/smoke.log"
trial(){
  local id=$1 scheme=$2
  shift 2
  local name="$scheme-$id"
  echo "$(date -u +%FT%TZ) started $name" | tee -a "$out/order.txt"
  taskset -c "$cpu" ./matched "$scheme" "$@" > "$out/$name.log"
  grep -q 'ok=1$' "$out/$name.log"
  echo "$(date -u +%FT%TZ) completed $name" | tee -a "$out/order.txt"
}
# The shortcut run includes a distinct terminal CRT control.
case ${2:-primary} in
residues)
  for scheme in residue180 residue128; do trial 1 "$scheme"; done
  for scheme in residue128 residue180; do trial 2 "$scheme"; done
  for scheme in residue180 residue128; do trial 3 "$scheme"; done
  ;;
shortcut)
  for scheme in terminal fused; do trial 1 "$scheme"; done
  for scheme in fused terminal; do trial 2 "$scheme"; done
  for scheme in terminal fused; do trial 3 "$scheme"; done
  ;;
primary)
# Fresh process, keys and inputs for every observation. Vary the order.
for scheme in tensor ab ba paired interval175 interval full; do trial 1 "$scheme"; done
for scheme in full interval interval175 paired ba ab tensor; do trial 2 "$scheme"; done
for scheme in paired interval175 tensor full ba interval ab; do trial 3 "$scheme"; done
# One sensitivity trial per scheme. Only the shared shift generator changes.
for scheme in interval175 ab ba paired tensor interval full; do trial aes "$scheme" aes; done
  ;;
*) echo "Unknown suite" >&2; exit 2 ;;
esac
(cd "$out" && sha256sum -- *.log *.txt *.sha256 > SHA256SUMS)
echo "All trials passed."
