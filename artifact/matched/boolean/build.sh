#!/usr/bin/env bash
# Build a separate binary without changing the archived sources.
set -euo pipefail
cd "$(dirname "$0")"
out=${1:-../../../build/boolean}
mkdir -p "$out"
out="$(realpath "$out")"
stage="$(mktemp -d "$out/stage.XXXXXXXX")"
trap 'rm -rf -- "$stage"' EXIT
sha256sum build.sh integrate.py _go/*.go _go/*.s ../aws-20261218/{source,extra}.sha256 >"$out/overlay.sha256"
(cd .. && sha256sum --check --quiet aws-20261218/{source,extra}.sha256)
cp ../*.go ../*.s ../go.mod ../go.sum "$stage/"
cp _go/*.go _go/*.s "$stage/"
integrate=$(realpath integrate.py)
cd "$stage"
python3 "$integrate"
export CGO_ENABLED=0 GOAMD64=v3 GOOS=linux GOARCH=amd64
go mod verify
go build -mod=readonly -trimpath -buildvcs=false -o "$out/boolean" .
go version -m "$out/boolean" | sed '1s/.*: go/boolean: go/' > "$out/build.txt"
(cd "$out" && sha256sum boolean >> build.txt)
if [ "${CHECK_GO:-0}" = 1 ]; then
    go test -mod=readonly -trimpath -buildvcs=false -count=1 -v .
fi
