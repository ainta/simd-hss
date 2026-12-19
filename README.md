# Full-Density SIMD for Homomorphic Secret Sharing

Sunghyeon Jo · QED

This archive contains the implementations, recorded trials and arithmetic error calculations for Section 5 and Appendix B. The [experiment guide](artifact/matched/README.md) explains the common benchmark setup.

## Verify the results

Download the repository or clone it, then run the following commands from its root with Python 3.10 or later. Both checks run offline using the Python standard library.

```sh
python3 artifact/matched/boolean/report.py --data-only
python3 artifact/matched/report.py
```

The Boolean check covers 180 trials. The second check covers 347 trials across 36 configurations, including the signed computations and additional experiments. Both commands recompute the published summaries from the underlying records. To run both checks and eight regression tests together, use `make verify`.

| Paper | Records | Quantities to compare |
|---|---|---|
| Table 3, Boolean multiplication | [Summary](artifact/matched/boolean/summary.csv) · [Trials](artifact/matched/boolean/trials.csv) · [Error calculations](artifact/matched/boolean/certificate.py) | `mul_ms`, `mul_us`, `arithmetic_bits` |
| Table 4, signed multiplication | [Summary](artifact/matched/aws-20261218/summary.csv) · [Trials](artifact/matched/aws-20261218/trials.csv) · [Error calculations](artifact/matched/bounds.py) | `mul_us`, `mul_switches`, `certified_bits` |
| Section 5.2, reusing memory | [Signed schedules](artifact/matched/aws-20261218/README.md) · [Verification](artifact/matched/report.py) | `program_us` for `restored`, `first` and `again` |

`mul_us` is the median CPU time per occupied slot per server for multiplication. `program_us` includes the load and release. For the Boolean workload the error bound covers 2²⁰ complete packed executions. For the signed workload it covers one complete program, including both releases for `again`.

## Reproduce a benchmark

See the [Boolean instructions](artifact/matched/boolean/README.md) and [signed instructions](artifact/matched/aws-20261218/README.md) for the Go build, CPU affinity and memory requirements. Running a new benchmark requires a suitable Linux host. The offline checks above use the recorded runs.

## Provenance

The experimental snapshot corresponds to `f4d5865c59135561bcb3d3fc4f0d8e85fadab438` in the original research repository. The original module name in `go.mod` and historical commit identifiers in the logs belong to that build. Source files, measurements and checksum manifests retain their original bytes. The [shared Python helper](artifact/simd/check.py) supplies the primality test used by the verification scripts. All inputs for the checks above are included here.
