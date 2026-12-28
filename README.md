# A deterministic approximation below 3.48 for metric minimum latency

**Qian Peng and Peiwei Wu** · Version 1.0.0 · December 28, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [GitHub repository](https://github.com/zxcipo753/metric-minimum-latency-deterministic-approximation-below-348)

## Result

For a finite symmetric metric with a specified start and unit-weight clients, the algorithm returns an order whose total first-arrival time is at most $\mathcal R$ times the optimum. The deterministic polynomial-time guarantee is **strictly below 3.48**. Including distance rounding, the refined bound is

$$
\mathcal R = (1+10^{-6})\frac{76291}{17500\log(7/2)} < 3.4799002 < 3.48.
$$

The seven-place upper bound is rounded upward. Section 8.1 encloses the natural logarithm using a positive series and a geometric tail bound.

The algorithm computes a shortest path on $n+1$ states. Each state bounds the number of clients still waiting. Each arc uses a closed traversal or two open traversals with a common endpoint. Section 4 gives the construction. Sections 5–8 use a geometric time grid and distributions on trees to analyze the same deterministic algorithm. Appendix A explains the limits of simpler estimates. Appendix B illustrates reciprocal weighting on a six-client star.

## Verify the release

Run these commands from the release directory before rebuilding the PDF.

```sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
```

The checksum manifest covers the five public files. The verifier uses Python 3.9 or later with the standard library and assertions enabled. A successful run exits with status 0 and ends with `All checks passed.`

The script uses exact fractions to check the five square-completion margins, the four affine forms in equation (20), the logarithm enclosure, and the upward rounding. Finite tests also cover the following cases.

| Test | Coverage |
| --- | ---: |
| Orders checked before and after scaling | 49 |
| Directed tree comparisons against exact walk optima | 6,661 |
| Rooted trees on subsets of a five-vertex metric | 212 |
| Closed and open parity cases | 36,568 |
| Odd cuts | 270,940 |
| Small metrics checked against exhaustive latency optima | 5 |
| Synthetic sequences with both pairings and the closed comparison | 112 |
| Affine charge tests | 10,512 |

The proof establishes the general guarantee. The script enumerates matchings on small instances and uses synthetic data to test inequalities involving expectations. The polynomial-time algorithm uses minimum-weight perfect matching. Its worst-case degree is high, and the release makes no claim about large-instance performance.

## Build the paper

The bibliography is embedded in `main.tex`. With Tectonic and the required LaTeX packages cached locally, use a separate build directory to preserve the released PDF.

```sh
mkdir -p build
tectonic --only-cached --keep-logs --outdir build main.tex
```

The release was compiled with Tectonic 0.17.0. The output is `build/main.pdf`. Build timestamps and font subsetting can change the bytes of a locally compiled PDF.

## Citation

Qian Peng and Peiwei Wu. *A deterministic approximation below 3.48 for metric minimum latency*. Version 1.0.0, December 28, 2026. [Citation metadata](CITATION.cff) describes the preprint and its verification materials as a dataset.

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, formulated the algorithmic framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
