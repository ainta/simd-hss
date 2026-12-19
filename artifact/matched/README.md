# Comparing SIMD HSS implementations

This directory contains the common implementation and measurement records for Tables 3 and 4. With Python 3.10 or later, run these commands **from this directory** to check the archived results.

```sh
python3 boolean/report.py --data-only
python3 report.py
```

The [repository guide](../../README.md) maps the CSV fields to the paper. Download the entire repository so the verification scripts can import [the shared helper](../simd/check.py).

**18 December 2026** · [AWS report](measurements.pdf) · [Switch depth and asymptotics](asymptotics.pdf) · [Literature](LITERATURE.md) · [Offline viewer](aws-20261218/explorer.html) · [Medians](aws-20261218/summary.csv) · [Verification and reproduction](aws-20261218/README.md)

The Go implementation runs both our logarithmic construction and the faster two-stage construction. It also implements Jaehyung Kim's two Tensor constructions and the Interval scheme of Kim, Li, Lin and Liu. The [Tensor paper](https://opencryptology.org/2026/1569/versions/20261112T231958Z.pdf#page=26) provides an operation count and a correctness experiment. The CPU times for Tensor and Interval below come from our own code.

## Boolean inputs

The [Boolean comparison](boolean/) includes scalar BKS, client-packed Interval, both Tensor constructions, fixed-key and leveled full density, and a degree-two direct CRT control. The [measurements](boolean/summary.csv) use a total arithmetic error target of $2^{-40}$ across $2^{20}$ packed operations. We report per-slot throughput and full-batch latency. See [the archive verifier](boolean/report.py) for the checks in Appendix B.

## Signed inputs, one server per occupied slot

The eight primary cases each ran 20 times on one pinned AMD EPYC 9R05 core of the same AWS machine. Every case used Go 1.24.4, Lattigo v6.1.0 and the same input distribution. The arithmetic target is $2^{-180}$ for the signed program. The dimensions, plaintext representations, key assumptions, moduli and error distributions differ. The complete [record](aws-20261218/) includes setup, client time, peak process memory, data sizes, release, all individual trials and the controls.

| Implementation | Occupied slots | Multiply on prepared memory, µs | Load, multiply and release, µs | Both inputs, B/slot/recipient |
|---|---:|---:|---:|---:|
| Full density, separate load | 65,536 | 161.43 | 202.14 | 1,856 |
| Full density, fused load | 65,536 | — | 59.13 | 1,856 |
| Full density, compact input | 65,536 | — | 62.24 | 928 |
| Tensor C1, A → B | 162 | 286.10 | 629.25 | 163,840 |
| Tensor C1, B → A | 162 | 331.14 | 631.54 | 163,840 |
| Tensor C1, paired | 162 | 619.79 | 1,246.57 | 327,680 |
| Tensor C2 | 495 | 663.16 | 696.09 | 58,647 |
| Tensor C1, assigned load A → B | 162 | 296.23 | 356.50 | 163,840 |
| Tensor C1, assigned load B → A | 162 | 333.74 | 394.50 | 163,840 |

The first column of times measures an existing memory times a prepared input. The second begins with two client ciphertext sets and includes load, preparation and release. All rows leave a memory that can be used again. A dash marks an instruction absorbed by the fused program. The last two rows are [additional C1 controls](aws-20261218/assigned/order.tsv) of 20 trials each. They let the client specialize the input used only for the load, removing a trace. The faster C1 program and C2 take **6.03×** and **11.77×** as much server time per slot as the fused program. The eighth primary case, `release`, keeps only additive output shares.

At full occupancy, sending all public material, one private unit share set and both inputs once per recipient takes **35,040 B/slot** for the fused program, **573,440** for assigned C1 and **557,149** for C2. [Table 3](measurements.pdf#page=6) gives the underlying sizes and setup times. The fused run uses a much larger batch. It takes 3.875 s per server for 65,536 slots, while assigned C1 takes 0.058 s for 162 slots.

The [continuation](aws-20261218/observed/again-01.log) releases both $xy$ and $xyz$. It uses a fresh encrypted third vector and a second authenticated multiplication from coefficient memory. In the [two-client comparison](private.go), the clients encrypt digit predicates, and the servers compute one comparison per slot. The predicate expansion is included in [Table 5](measurements.pdf#page=8).

## Running the code

From the repository root, Python 3.10+ suffices for `make matched-check`. To compile the measurement drivers, use Linux x86-64 with Go compatible with [go.mod](go.mod). The recorded build targets AMD64 v3 and selects AVX-512 IFMA at runtime. Set `HSS_DISABLE_IFMA=1` to disable these kernels. The small examples check algebra and implementation only.

```sh
make matched-build
build/matched/matched product -logN 8 -direct -again -audit
build/matched/matched private -logN 8 -bits 4 -window 2 -direct -audit
build/matched/matched product -logN 16 -direct -plan-only
build/matched/matched log -logN 16 -counts
```

For full-size timings, CPU affinity, memory requirements and hashes, follow the [experiment guide](aws-20261218/README.md). To build the two supplements from [asymptotics.tex](asymptotics.tex) and [measurements.tex](measurements.tex), use `make matched-notes`. The PDFs go in `build/matched/notes/`.

## Algorithms and verification

* [Plan selection](plan.go) chooses the factors, digit widths, block boundaries and key schedule before execution. [Exact fractions](bounds.py) independently check the displacement bounds and counts. [The verifier](report.py) audits the measurements and reproduces the CSVs.
* [Program execution](program.go) runs both roles and keeps secret-dependent checks outside the server timers. [Key generation](stream.go), [the two input formats](client.go), [CRT digits](gadget.go) and [level changes](dense.go) implement the leveled construction. [Rounding and accumulated lifts](compact.go) share work across the inner and outer rotations.
* [Column operations](log_eval.go) and [the fixed-key transform](log_transform.go) implement the logarithmic algorithm. [Switch checks](switching.py), [integer heights](heights.py) and [projectors](projection.py) test the mathematics of the new [theory note](asymptotics.pdf). These algebra tests are separate from timed HSS execution.
* [C1](trace.go), [a specialized load](assigned_test.go), [C2](projector.go) and [Interval](interval.go) share arithmetic code. [Mixed-radix transforms](fft.go) handle the non-power-of-two cyclotomic dimensions. [Kernel tests](kernels_test.go) check arithmetic including the vectorized paths when available.

## Earlier experiments

[Earlier trials](results/trials.csv) and their [summary](results/summary.csv) predate the comparison in Section 5. For the paper, use the [Boolean summary](boolean/summary.csv) and [signed summary](aws-20261218/summary.csv).
