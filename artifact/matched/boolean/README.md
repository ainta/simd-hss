# Boolean multiplication in SIMD HSS

[Table 3 and Appendix B](../../../README.md) · [Medians](summary.csv) · [Individual trials](trials.csv) · [Ratios](ratios.csv) · [Arithmetic bounds](aws-20261218/charges.txt) · [Raw logs](aws-20261218/logs/) · [Hardware](aws-20261218/hardware.txt)

How much CPU time does one server spend multiplying a stored bit vector by an encrypted input? We follow the scalar BKS and Interval comparison in [Kim et al., §§1.2 and 7](https://opencryptology.org/2026/485.pdf#page=49). Their numbers are estimates based on primitive timings. The times here are measurements of our Go implementations. The client can encode each operand according to its role. All cases execute a load, a restricted multiplication and a release modulo 1,179,649. The multiplication timer includes the work to produce the output memory.

## What to compare

For each trial let $u_0,u_1$ be the servers' CPU seconds on the multiplication and $S$ the occupied slots. We take the median over 20 trials of $10^6(u_0+u_1)/(2S)$. Each full batch takes $1000(u_0+u_1)/2$ ms per server. Both servers ran serially on one pinned CPU. No network transfer is included.

| Implementation | Slots | ms per batch | µs per slot | µs per slot through release |
| --- | ---: | ---: | ---: | ---: |
| Scalar BKS | 1 | 0.494 | 493.61 | 1,076.98 |
| Interval | 32 | 2.575 | 80.48 | 99.52 |
| Tensor C1, A to B | 100 | 8.155 | 81.55 | 101.87 |
| Tensor C1, B to A | 100 | 11.038 | 110.38 | 130.74 |
| Tensor C1, paired | 100 | 19.286 | 192.86 | 229.69 |
| Tensor C2 | 198 | 16.046 | 81.04 | 86.42 |
| Full density, fixed key | 32,768 | 823.665 | 25.14 | 40.40 |
| Full density, leveled | 32,768 | 874.516 | 26.69 | 42.08 |
| Direct BKS CRT, degree two | 16,384 | 1.196 | 0.073 | 0.171 |

The last column takes a separate median of load plus multiplication plus release in the same trial. Setup, encryption, payload sizes and peak resident memory are in [summary.csv](summary.csv). Each CSV column has its own median. The main ratios divide the two medians. [ratios.csv](ratios.csv) also reports the median of the 20 within-round ratios and the sixth and fifteenth order statistics.

* At full occupancy, Interval reduces scalar time per product by a factor of 6.13. Full density saves another factor of 3.20 with the fixed key and 3.02 with independent keys. Typed C1 alternates representations. Paired C1 supports addition between arbitrary memory wires.
* Interval takes about 2.6 ms for 32 entries. Projecting from the two batch medians, 319 sequential Interval batches cost less than one full-density fixed-key batch. A width of 10,209 is the first that needs 320 batches. This calculation omits setup, assumes full batch costs with padding, and uses one core. The fixed-key public material alone is 871 MB.
* For one product, direct CRT wins by a large margin. Its parameters cover degree two. Multiplying further requires a coefficient budget for higher degree. The other rows restore a memory bounded in terms of the logical values. See the [signed experiments](../aws-20261218/) for a continuation with two releases and a stricter error target.

## Parameter selection

We chose the [nine configurations](profiles.tsv) before recording the 20 rounds. Exploratory runs do not enter the medians. These are feasible choices among the candidates we considered. We have no global optimality claim.

* **Scalar BKS and Interval** use 161 and 175 bits at degree 8,192, respectively. We split the rounding modulus separately for each and count the tag, every output coefficient and the release. Interval uses the authors' 7,168-position binary secret. The client packs the two orientations directly. Increasing to 64 entries and degree 16,384 at the same width fails our sufficient error bound. The wider alternative is checked by [test_report.py](test_report.py).
* **Tensor** uses one common C1 grid for both directions and their paired version, with conductors 256 and 125, and four 48-bit limbs. C2 uses conductors 81, 5 and 49 and four 51-bit limbs. The [signed suite](../aws-20261218/) also covers the published grids of [Kim, §5](https://opencryptology.org/2026/1569.pdf#page=26).
* **Full density** uses a single auxiliary ring with two 42-bit factors. Splitting public weights into two digits on each side of the product allows a single residue branch at degree 32,768. Earlier passes use 3/6 and 5/10 limbs for memory/ciphertext, with 7/14 for the product and reverse passes. The degree, auxiliary width, branch count, digit counts, and rectangular transform sizes are explicit in [the certificate](certificate.py) and the logs. More branches can lower the required degree at the cost of repeating the transforms.
* **Direct CRT** uses the output field as a limb of the rounding modulus. The servers can release by projection to this limb. It uses degree 16,384 and a 261-bit ciphertext modulus.

The common arithmetic budget is $2^{-40}$ over $2^{20}$ **packed** operations. Each charge covers a whole load, product and release for fixed inputs independent of the keys. We use an analytical union bound over all occupied slots and both components under ideal counter-mode translations. Using AES adds a pseudorandomness assumption. These 180 trials check the implementation. The bound comes from [certificate.py](certificate.py), independently of observed success.

We target Category 128. [Table 5.2 of the HE guidelines](https://cic.iacr.org/p/1/4/26/pdf#page=12) gives width references for ternary secrets in power-of-two rings. We use them as a screen. The full-density implementation uses centered binomial errors. We use the published structured binary choice for Interval and a dimension and width heuristic for the powerful-basis Tensor rings. This does not establish equal concrete hardness. The fixed-key construction also assumes joint security of the specified key images. The leveled construction uses acyclic keys under decisional Ring-LWE.

## Verify the archive

From the repository root, with Python 3.10 or later, run

```sh
python3 artifact/matched/boolean/report.py --data-only
python3 artifact/matched/boolean/test_report.py
```

The first command checks both source manifests, the exact trial set and order, prime lists, key and operation counts, arithmetic bounds, and trial and median CSV files. Without `--data-only` it also checks the values in `paper/simd.tex` when the paper is present. The second reads the raw clocks independently in integer nanoseconds and checks that altered logs fail validation. The repository target `make simd-check` includes both commands.

## Reproduce on a dedicated benchmark host

We used an AWS EC2 `m8azn.24xlarge` with an AMD EPYC 9R05, Ubuntu 24.04.5 and Go 1.24.4. The machine supports AVX-512 IFMA. The build applies [the Boolean changes](_go/) to a temporary copy of the [signed Go source](../) after verifying its checksums. It leaves the signed implementation and the archived measurements intact.

```sh
work=$(mktemp -d)
CHECK_GO=1 bash artifact/matched/boolean/build.sh "$work/bin"
python3 artifact/matched/boolean/record.py "$work/bin" "$work/run" --cpu 4 --rounds 20
(cd "$work/run" && sha256sum --check --quiet SHA256SUMS)
```

The recorder requires a new output directory and sets the CPU affinity, Go runtime settings and case order. Each invocation uses fresh keys, bits and shifts. See [order.csv](aws-20261218/order.csv) and [build.txt](aws-20261218/build.txt) for the archived run. To check a fresh 20-round run on the same hardware profile, use a separate copy of this repository, substitute the run directory for `artifact/matched/boolean/aws-20261218` in that copy and regenerate the CSV files there with `report.py --write --data-only`. Timing results will vary.
