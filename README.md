# A deterministic approximation below 3.467974 for weighted metric minimum latency

**Qian Peng and Peiwei Wu** · v1.1.2 · First published December 28, 2026

[Concept DOI](https://doi.org/10.5281/zenodo.25719702) · [Previous release, v1.1.1](https://doi.org/10.5281/zenodo.25739971)

Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/metric-minimum-latency-deterministic-approximation-below-348)

## Results

Starting from a prescribed point in a finite symmetric metric, the server minimizes the sum of weighted first-arrival times. Distances and arbitrary nonnegative client weights are rational numbers encoded in binary. The algorithms are deterministic and run in polynomial time for each fixed block size.

| Maximum trees per block | Approximation ratio | Certified upper bound including rounding |
| ---: | ---: | ---: |
| 6 | < 3.46857 | 3.468566204861 |
| 60 | < 3.467974 | 3.467973168850 |

Both bounds apply to unit weights as well. The introduction places them alongside the classical geometric bound and [Correia’s single-vehicle result](https://doi.org/10.5281/zenodo.25302559). The proof of Lemma 1 specializes the [rooted prize-collecting walk algorithm of Dezfuli, Friggstad, Post and Swamy](https://doi.org/10.1007/978-3-031-06901-7_15). The last column gives upward-rounded bounds on the analysis constants.

The algorithm compares walks with lists of trees, uses local scales for lengths and missing weights, and finds a shortest path on bounds for the weight still waiting. The main estimate holds with the last tree in a block fixed. This lets the preceding tree depend on which clients the last tree misses. Sections 2–5 give the construction and the block proof. Sections 6 and 7 derive the two guarantees.

**Exact obstruction.** Section 8 determines the worst value of the discounted prefix accounting rule when the distance to the last prefix client is a constant fraction of the deadline. The value is the unique crossing of the optimized single and pair costs in equation (23). It lies strictly between **3.46733526 and 3.46733528**. Weighted and unit-weight metric families approach this limit even with arbitrary spacings and disjoint pairings. The result concerns the stated charges. It gives no hardness threshold, routing integrality gap or lower bound on the actual returned latency. The exact supremum for varying radial fractions remains open.

## Lean 4 companion

The separate archive `WeightedMinLatency-lean4-e2e-v112.tar.gz` contains the Lean 4.35.0 library, the proof export and two sets of verification logs. Start with the archive’s `README.md` and `SCOPE.md`. Its `SHA256SUMS` covers the companion files.

* `MinLatency.theorem_1_approx` proves that the computed order is a permutation and bounds its latency for both block sizes, including both rounding losses and zero optimum.
* `MinLatency.approxAlgorithmW_ticks_le` bounds the charges recorded by the same algorithm in the binary rational table model. The bound is polynomial for fixed block size. A relaxation and a matching step each carry a budget. The theorem does not count individual machine instructions or predict elapsed time.
* `MinLatency.theorem_2_barrier` and `MinLatency.real_radial_families` cover the constant-fraction obstruction and both limiting metric families. The four lemmas and the continuous potential bound are proved within the library. The numerical tests below supply no proof assumptions.

## Verify the release

Run from the release directory with Python 3.9 or later and assertions enabled. The script uses only the standard library and reads no external data.

```sh
shasum -a 256 -c SHA256SUMS.txt
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -IB -W error verify.py
```

The manifest covers exactly five files, `CITATION.cff`, `README.md`, `main.pdf`, `main.tex` and `verify.py`. It excludes [the Zenodo metadata](.zenodo.json) and the manifest itself. A successful verification ends with `All checks passed.` and exits with status 0.

The numerical certificates use exact fractions. The paper gives the reductions from continuous inequalities to the finite checks, including the one-sided interpolation error and the logarithm remainder bound.

| Check | Coverage |
| --- | ---: |
| Six-tree schedule, equation (18) | 54 endpoint evaluations |
| Sixty-tree potential, equation (21) | 73,697 breakpoints on 5,000 slices |
| Tiling and interval rounding | 24 windows and 2,012 interval cells |
| Deadline removal | 476 deletions in 96 schedules |
| Obstruction, equation (24) | Rational sign enclosures and 16 metric families |
| Directed tree comparison against exact walk optima | 6,661 instances |
| Local scales and supporting directions | 96 tests |
| Rooted trees and weighted subtree comparisons | 212 trees and 3,953 comparisons |
| Parity correction | 36,568 modes and 270,940 odd cuts |
| Synthetic conditional estimates | 13,600 checks |
| Traversal directions on four small graphs | 45,312 checks |
| Fixed final trees and continuation prices, equations (6) and (5) | 1,192 and 384 checks |

The finite tests include hypothetical inputs above total weight. The first traversal always uses the supplied input as its initial bound. Each subsequent bound also accounts for the union of the trees already visited in the block.

The four small graphs use the six-tree algorithm with exhaustive matching. One has optimal latency 641/6, returned latency 346/3 and graph bound 1483/12. The sixty-tree checks verify the scheduling estimates. The full 59 rounds of nested lists have a high polynomial degree and were not benchmarked at scale.

## Check the companion

Extract the companion in an empty directory named `bundle` alongside this directory, named `upstream`. Run the following from `bundle` with XZ Utils available. The five archived C files suffice for the accounting check. The statement comparison uses the identical manuscript source in both releases.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS
python3 -IB -W error accounting.py
python3 -IB -W error inspect_archive.py
python3 -IB -W error verify_export.py
python3 -IB -W error scope_audit.py ../upstream/main.tex logs
python3 -IB -W error scope_audit.py ../upstream/main.tex recheck
```

## Build the paper

The bibliography is embedded. The archived PDF uses Tectonic 0.17.0 with a fixed creation date. From the release directory, use a fresh directory and a populated Tectonic cache.

```sh
build_dir=$(mktemp -d)
cp main.tex "$build_dir/"
(cd "$build_dir" && SOURCE_DATE_EPOCH=1798416000 tectonic --only-cached -Z deterministic-mode main.tex)
cmp main.pdf "$build_dir/main.pdf"
```

## Citation

Qian Peng and Peiwei Wu. *A deterministic approximation below 3.467974 for weighted metric minimum latency*. Preprint, v1.1.2, December 28, 2026. [GitHub repository](https://github.com/zxcipo753/metric-minimum-latency-deterministic-approximation-below-348).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
