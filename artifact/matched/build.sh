#!/usr/bin/env bash
# Build once and use this exact executable on each comparison machine.
set -euo pipefail
cd "$(dirname "$0")"
export CGO_ENABLED=0 GOAMD64=v3 GOOS=linux GOARCH=amd64
out=${1:-../../build/matched}
mkdir -p "$out"
go mod verify
go test -count=1 ./...
go build -mod=readonly -trimpath -buildvcs=false -o "$out/matched" .
go version -m "$out/matched" | sed '1s/.*: go/matched: go/' > "$out/build.txt"
sha256sum -- *.go *.s go.mod go.sum build.sh run.sh measure.py > "$out/source.sha256"
cp run.sh measure.py "$out/"
(cd "$out" && sha256sum matched run.sh measure.py build.txt source.sha256 > inputs.sha256)
