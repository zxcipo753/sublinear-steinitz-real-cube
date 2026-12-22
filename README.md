# A sublinear Steinitz bound for the real cube

**Qian Peng** · [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · Corresponding author · [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)  
**Peiwei Wu** · [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)

Preprint dated December 22, 2026 · Package version 1.0.0

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Preprint metadata](.zenodo.json)

## Result

Every finite indexed family of real vectors in $[-1,1]^d$ with sum zero has a permutation for which all partial sums have maximum norm at most

$$
C\sqrt d\,\log^{3/2}(ed).
$$

The constant is absolute and the bound is independent of length and multiplicities. Theorem (I) gives a related signing bound for intervals of overlap $w$ carrying cube vectors. Theorem 1 follows by scheduling the copies in sparse dependencies of exact cluster means and cutting the resulting walks at last visits to unit cells. Appendix A gives an independent proof of the scheduling lemma.

The upper bound is sublinear in $d$. A lower bound of order $\sqrt d$ holds even for sign vectors in every dimension. The sharp square-root estimate and an unrestricted sublinear bound for prescribed-order signed prefixes remain open.

## Reproduce the checks

From the directory containing these files, run

```sh
python3 -I -B -W error verify.py
```

The program requires Python 3.8 or newer and only the standard library. It reads no external files and uses no network services. It requires assertions, uses fixed seeds for witness searches and checks inequalities with integers, rational numbers or exact elements of $\mathbb Q(\sqrt2)$. Successful execution ends with `ALL FINITE CHECKS PASSED` and exit status 0.

| Manuscript | What the program checks |
| --- | --- |
| §2.1 | Floating-variable signing with exact weighted-sum invariants, followed by forward-plus and reverse-minus splitting inside every class. Separate tests include 28 centered families and 736 sign splits. |
| §2.2 | The six embedded coupling rows and all 27 vertex triples, a barycentric mixture, detailed balance for a finite law and a hyperbolic-cosine identity in rational exponential coordinates. |
| §§3.1–3.2 | Endpoint atoms and gaps, 4,054 short variance blocks, nine longer blocks with strictly positive proper-prefix exit probabilities, and two collections of 2,880 and 46,080 positive-association tests. |
| §§3.2–3.5 | Both prefix orders for a crossing of 131,072 intervals. All-negative signs pass the projection test but fail the coordinate bound. Reversing the successful signing preserves the norm and fails the projection test. Further tests check 3,250 fourth-power inequalities, 1,637 mixed Hessian estimates, inherited marks, old gradients and the summed potential estimate. |
| §§4–5 and Appendix A | Each schedule runs on the same 31 zero-sum families, comprising 395 original indices per method. Checks include exact affine elimination, irrational splits, allocation by floors, prefix tracking, interpolation inside packets, preservation of every index and expansion of true totals. Another 3,905 scalar walks test the last-visit partition. |
| §6 | Hadamard half-subsets through order 16, row repetition through dimension 64, open pairs and singles, and weighted overlaps with interleaved exceptions. |
| Appendix A | All 216 triples of half-open intervals on four endpoints, four larger crossing families, both limits at window breakpoints, six additional schedules and selected candidate slots at multiplicities up to $2^{293}+1$. |

The finite checks use a biased search for crossing witnesses and verify the returned signs on both orders. Some norm tests on small examples follow from the triangle inequality alone. The large crossing distinguishes the two constraints. The outer order on short compressed examples is found by subset dynamic programming, with a cap of 17 units. Very large multiplicities are tested through selected indices or exact formulas.

The proofs in the manuscript establish continuous stationarity, the uniform probability estimates and the universal results for real inputs. The program supplies finite consistency and witness checks. It is neither a formal proof nor a general-purpose ordering algorithm.

## Build the manuscript

```sh
tectonic main.tex
```

The bibliography and both TikZ figures are embedded in the source. No separate bibliography program, graphics files or Python step is needed for compilation. A first Tectonic run may need to retrieve standard TeX packages.
