# One-core HSS measurements, 17–18 December 2026 UTC

[Measurements and proofs](../measurements.pdf) · [Asymptotic comparison](../asymptotics.pdf) · [Methods in related work](../LITERATURE.md) · [Medians](summary.csv) · [Individual timings](trials.csv) · [Ratios](ratios.csv)

One logical processor of an EC2 `m8azn.24xlarge` ran all measurements sequentially. The [machine](hardware.txt) has an AMD EPYC 9R05 and one thread per core. The [build](build.txt) uses Go 1.24.4, Lattigo v6.1.0 and Linux amd64 v3. The code selects AVX-512 IFMA kernels on this machine except in the explicit portable control. Each trial starts a new process and makes fresh keys, inputs and common randomness. No network transfer is timed. The CPU frequency was left to the machine.

## Which timing answers which question?

* **Multiplying a memory that already exists.** Use `mul_us` for a prepared input and `mul_ready_us` to include its preparation. The main rows are `restored`, `c1a`, `c1b`, `c1pair` and `c2`. C1 changes the type of the memory unless both representations are requested. The paired variant retains both types of the same 162 entries.
* **Starting with two encrypted vectors.** Use `program_us` for the whole server computation through the first output. Both `first` and `compact` fuse the load with the first product and retain an authenticated coefficient memory. The C1 controls `load-a` and `load-b` likewise specialize the load when the client knows the input roles. In `release` the server returns output shares and keeps no such memory. Comparing that terminal case to a restored product would change the task.
* **Using a product again.** The `again` program first returns shares of $xy$ and then of $xyz$ after multiplying the same memory by a fresh third vector. Here `prefix_us` covers the first output, `mul_us` is the second multiplication, and `program_us` covers both outputs.
* **Comparing 16-bit words.** The `public` rows use the public threshold 42,405 with every 16-bit value represented once. In `private` and its variants each of two clients supplies an encrypted word via digit predicates. All 65,536 positions are active. The input bandwidth includes the predicates and every CRT branch. The client timer includes the work of both clients.
* **Checking the logarithmic construction.** The `logarithmic` row is one execution of the fixed-key algorithm at degree 1,024 using a 7,680-bit ciphertext modulus. It checks the construction and runs at a different parameter set from the large two-stage implementation. Larger counts from `log -counts` are calculations.

For a signed trial, each coordinate is independently uniform in $[-3,3]$. The binary Interval control uses bits. Outputs are shares modulo 257. Both servers run in one process so the harness can check all slots and authenticated differences. An offline verifier checks every log, including the final success flag. The verifier checks the recorded evidence for those executions. It does not have the secret keys to rerun the in-process audits.

## Experiments and provenance

| Records | Trials | Selection |
|---|---:|---|
| [Primary and auxiliary suites](observed/order.tsv) | 238 | Eight primary cases × 20, ten controls × 5, three public comparisons × 5, three private comparisons × 3, four single-run checks |
| [Additional C1 controls](assigned/order.tsv) | 100 | Five cases × 20, including two repeats of typed C1 in the same test executable |
| [Earlier executable on this host](previous/order.tsv) | 9 | Three programs × 3 historical controls |

The primary run used [measure.py](../measure.py) from commit `e723479e491228a92451a9e409a908d971b4cddc`. The host copy ends in one additional empty line. The driver rotates the first case of each round. The supplementary run used [assigned.py](../assigned.py) after the primary run. Its `repeat-a` and `repeat-b` rows provide same-executable comparisons. The previous executable was built from `9deb755617499c574525f1052bf66db901851c58` with the same Go build flags. It used AES-CTR for shifts. These earlier controls were run before the primary suite. Development probes are outside all three samples. No observations from the recorded suites were trimmed.

[Host file digests](host.sha256) identify the three binaries and the two uploaded drivers. [Primary source hashes](source.sha256) and [supplementary sources](extra.sha256) cover the executable sources. [Archive hashes](evidence.sha256) cover both manifests, build, machine, on-host [test output](verify.txt), run metadata and order tables. Each order table contains the SHA-256 of every raw log. The first two order tables also give the per-trial start and completion times in UTC, commands and IFMA override. The earlier controls have only start times.

## Units and boundaries

| Column | Meaning |
|---|---|
| `n`, `slots` | Ring degree and number of independent entries |
| `q_bits`, `p_bits`, `t_bits` | Ciphertext, sharing and auxiliary bit lengths for the corresponding construction. In Tensor, $q=p\Delta$. |
| `program0_s`, `program1_s` | Per-process CPU seconds for the two parties measured separately, each charged any common query work |
| `program_s` | Mean of those two times in a trial |
| `program_us` | $10^6$ times that mean divided by active slots |
| `prep_us`, `eval_us`, `common_us`, `release_us` | Components of the whole program in microseconds per server and occupied slot |
| `setup_s`, `client_s`, `audit_s` | Public constants plus dealer work, client input encryption, and instrumented checks, separately timed |
| `input_bytes`, `input_B_slot` | All input vectors for one recipient in total and per occupied slot |
| `fresh_B_slot` | Public data, private unit shares for one recipient and encrypted inputs, together divided by slots |
| `setup_us`, `client_us` | Setup and client CPU costs individually in microseconds per occupied slot |
| `fresh_cpu_us` | Setup, client and both server program times, summed within each trial in microseconds per slot. Measures total work across roles. |
| `public_bytes`, `unit_bytes` | Public encryption and evaluation material, and private unit shares for one server |
| `peak_kib` | Maximum resident set including setup, both parties and test harness, KiB |
| `switches`, `base_products`, `dd`, `ct_share` | Counts for the full program per server. Two distributed decryptions per base product, one per switch and two ciphertext–share products per decryption. |
| `mul_switches` | Switches for a single multiplication from bounded memory when that instruction occurs |
| `certified_bits` | $e$ such that the audited arithmetic failure bound is at most $2^{-e}$ with independent uniform translations. It includes all releases. |
| `ideal_ctr_bits` | Corresponding bound in the ideal-permutation counter-mode model where checked |
| `target` | Arithmetic correctness target for the recorded computation. The parameter choices and hardness assumptions are separate. |

Medians are computed after combining both roles within each trial. Minima and maxima use the same per-trial convention. A blank field means that the statistic does not apply. The ratio table gives ratios of medians. When cases were rotated together it also gives the median, extremes and order statistics 6 and 15 of the 20 within-round ratios. Those statistics describe the runs. The supplementary C1 timings were collected later and have no paired ratios with the primary suite.

The byte counts assume each RNS residue occupies eight bytes. They exclude locally computed matrices, seeds and framing. A ciphertext pair of ring elements at degree $N$ over $L$ primes uses $16NL$ bytes. One can transmit common public data once. The raw files use fresh setup for every trial.

## Verify and reproduce

From the repository root, Python 3.10+ suffices to run the offline checks.

```sh
make matched-check
```

To build the Go code and run new experiments, choose an available Linux CPU in place of 4. The largest programs use tens of GiB. Run one suite at a time. A fresh full run can take several hours on one core.

```sh
make matched-build
cd artifact/matched
python3 measure.py ../../build/matched/matched ../../build/own --cpu 4
python3 report.py --run ../../build/own --write

CGO_ENABLED=0 GOAMD64=v3 go test -c -trimpath -mod=readonly -buildvcs=false \
    -o ../../build/matched/assigned .
python3 assigned.py ../../build/matched/assigned ../../build/special --cpu 4
python3 report.py --assigned --run ../../build/special --write
```

A shorter primary-only run uses an explicit suite name on both commands.

```sh
python3 measure.py ../../build/matched/matched ../../build/primary-only main --cpu 4
python3 report.py --run ../../build/primary-only --suites main --write
```

For the frozen observations, `python3 report.py` checks the archive and all three derived CSVs. `python3 report.py --write` replaces those CSVs after verification. `python3 present.py --write` renders the TeX numbers and `python3 explore.py --write` builds the [offline viewer](explorer.html). From the root, `make matched-notes` typesets the two supplements with pdfLaTeX.
