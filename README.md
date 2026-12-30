# Crossing the Square-Integrability Threshold for the Trilinear Hilbert Transform with Arbitrary Distinct Real Slopes

Qian Peng and Peiwei Wu · December 30, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.tex) · [Finite checks](verify.py) · [Repository](https://github.com/zxcipo753/trilinear-hilbert-transform-exponent-two-boundary-face) · [Citation](CITATION.cff) · [Deposit metadata](.zenodo.json) · [Concept DOI 10.5281/zenodo.25781035](https://doi.org/10.5281/zenodo.25781035)

## Main estimate

For pairwise distinct real numbers $0,c_1,c_2,c_3$, define the symmetric principal value on Schwartz functions by

$$
T_c(f)(x)=\operatorname{pv}\int_{\mathbb R}
  \prod_{j=1}^3 f_j(x+c_j t)\,\frac{dt}{t}.
$$

Theorem 1 gives $\|T_c(f)\|_r\le C\prod_{j=1}^3\|f_j\|_{p_j}$ for $1<p_j\le\infty$ and an absolute $0<\eta<1/12$ whenever

$$
\max_{1\le j\le3}\frac1{p_j}<\frac12+\eta,\qquad
\frac1r=\sum_{j=1}^3\frac1{p_j}>\frac12-\eta.
$$

Here $1/\infty=0$. The gain is independent of the slopes, even for irrational ratios. The constant depends only on the exponents and the ratio of the smallest to the largest slope distance. Sharp symmetric truncations converge in $L^r$ and almost everywhere for general inputs. We use the integral quasi-norm for $r<1$.

- Every ordering of $(2,2,p)$ gives $1/r=1+1/p$ for $2\le p\le\infty$, including $(2,2,2)\to2/3$ and $(2,2,\infty)\to1$.
- Taking $1/p_1=1/2+\eta/2$ and $p_2=p_3=12$ gives a Banach estimate with $p_1<2$.
- Taking all three reciprocals equal to $(1/2-\eta/2)/3$ gives $r=2/(1-\eta)>2$.

Theorem 9 proves the same strong bound for the maximal sharp symmetric truncation and the positive trilinear maximal function. Section 8.9 gives mixed sparse averages for both. For positive averages, interpolation with [Demeter–Tao–Thiele, Corollary 1.2](https://arxiv.org/abs/math/0510581) also covers a neighborhood of each finite-input tuple with $1<p_j<\infty$ and $\sum_j1/p_j=3/2$. This last interpolation uses positivity. For distinct nonzero integer shifts, Corollary 8.12 transfers the two maximal estimates in the displayed range to sequences and to invertible measure-preserving systems. The constants in these transfers may depend on the integers.

Theorem 11 gives the $\rho$-variation bound for every $2<\rho<\infty$ in the whole displayed range for the smooth increments
$$
\int_A^B\int_{\mathbb R} \Phi^{(4)}(t/a)\prod_j f_j(x+c_jt)\,dt\,\frac{da}{a^2},
$$
where $\Phi$ is any fixed compactly supported Gevrey profile of order two. A count for $W$ disjoint scale intervals chosen at each point costs $O_\epsilon(W^{1/2+\epsilon})$. Theorem 12 gives almost everywhere and norm convergence of the symmetric Hilbert sums and one-sided averages for integer shifts on sequences and on invertible probability-preserving systems. Lemma 8.15 shows that variation order two fails for odd $\Phi$ with $\Phi^{\prime\prime\prime}(0)\ne0$ and for sharp truncations. The upper variation bound concerns smooth increments. Theorem 12 does not identify the ergodic limit.

The full exponent range is not determined. Along the collision family in §O6 the norm at three square inputs grows at least as the inverse square root of the normalized separation.

## Proof and context

Theorem 1.1 of [Muscalu–Tao–Thiele](https://arxiv.org/abs/math/9910039) requires $k<n/2$ for a singular subspace of dimension $k$ and $n$ functions. Here $k=2$ and $n=4$. Their Theorem 13.1 allows a Wiener-algebra input, with the stronger norm $\|\widehat f\|_1$. For the progression with shifts $1,2,3$, [Tao](https://arxiv.org/abs/1505.06479) obtained a sublogarithmic bound for truncation norms when all input and output exponents are finite and strictly above one. [Demeter](https://arxiv.org/abs/0712.2494) proved failure for equal input exponents sufficiently close to one.

For that progression, [OpenAI, entry 086](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/An-L3-bound-for-the-trilinear-Hilbert-transform-October-5-2026/paper.pdf) proved $(3,3,3)\to1$. [Joris Roos’s project](https://github.com/roos-j/lean-trilinearht) formalized the Schwartz estimate. In [*Sparse domination and an extended $L^p$ range for the trilinear Hilbert transform* (arXiv:2610.39096v1)](https://arxiv.org/abs/2610.39096v1), Bingyang Hu proved the finite-input range $2<p_j<\infty$, $2/3<r<2$ in Theorem 1.1. Corollary 1.4 separately treats one infinite input with the others finite and above two when $1<r<2$. Hu’s Remark 2.6 records [OSVerify’s observation](https://osverify.github.io/cases/trilinear-hilbert.html) about the final event in a chain of mode graphs. Sections A7.2 and A7.4 verify the inclusion there.

We adapt the delayed fits, two-round coloring, historical masks, two mode graphs and sparse triple counting of OpenAI 086 (§§2–9) and the [formalization blueprint in Roos’s project](https://github.com/roos-j/lean-trilinearht/blob/7b4209609e6a7fb9d9935973ee8541495f943660/blueprint/formalization_blueprint.tex) (§§3–5, 9–15). Our three-cap crossing argument already appeared for the fixed progression in v2. The real-shift boundary argument is developed here. We take real differences before sampling one residual, transport phases between slots for arbitrary distinct real slopes, and prove norm convergence of sharp symmetric truncations in §8.4. Sections 8.5–8.8 allow one decreasing restriction and prove the maximal bounds. The proofs of Theorems 1, 9, 11 and 12 are self-contained and use no result from an unrefereed preprint.

The two manuscripts in [entry 154](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/overview.tex) on triple averages treat depth variation on prescribed blocks. See [Theorem 3.2](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Pointwise-convergence-of-triple-ergodic-averages-for-mixing-transformations-October-4-2026/pointwise-triple-ergodic-averages-mixing-transformations.pdf) for the progression and [Theorem 2.2 and Section 3](https://github.com/openai/math/blob/0364b3e06d1c3b91010358658966a9ae79491f15/preprints/Triple-ergodic-averages-with-distinct-integer-slopes-October-4-2026/triple-ergodic-distinct-slopes.pdf) for primitive integer shifts, smooth averages and the role of mixing in identifying the limit. Sections 8.10–8.11 here allow point-dependent intervals of scales, retain the local density gain and treat the signed singular sums.

For the averages, compare [Goel, Theorem 1.2](https://hexagonmath.org/2612.08220v1) in the Hölder range and [Qiu, Theorem A](https://hexagonmath.org/2612.03576v1) on jumps for bounded inputs along consecutive positive speeds. We give a separate proof for the stated exponent range, including $r<1$, and for the symmetric Hilbert sums.

D11 preserves a power of the test level after taking real differences. P6 gives a polynomial cost in log complexity. Sections 2–3, A3, A6, A7 and A11 track inputs that change with depth. Sections 4–7 prove the local gain, Section 7.1 tracks its uniformity and Section 8 passes to the line.

## Reproducing the finite checks

Keep [main.tex](main.tex) beside [verify.py](verify.py) for the document-reference test. From the directory containing both files, run the following with Python 3 and its standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

All 22 groups passed with exit status 0. The additional examples include decreasing restrictions on four atoms, child means, dilation moments, pulse intersections for integer shifts, synchronized resets, moment correction and a finite model of the variation obstruction. Section O7 of [main.tex](main.tex) describes the finite identities and examples tested. The main analytic estimates and convergence results remain outside the Lean development. The paper has not been independently refereed.

## Version history

| Release | Date | Scope |
| --- | --- | --- |
| [v1.0.0](https://doi.org/10.5281/zenodo.25781036) | December 30, 2026 | *Boundedness of the Trilinear Hilbert Transform on the Boundary Face with One Exponent Equal to Two* treated boundary faces at input or output exponent two for the fixed shifts $1,2,3$. |
| [v2.0.0](https://doi.org/10.5281/zenodo.25782493) | December 30, 2026 | *Crossing the Square-Integrability Threshold for the Trilinear Hilbert Transform* crossed both thresholds for the fixed shifts $1,2,3$. |
| [v3.0.0](https://doi.org/10.5281/zenodo.25784903) | December 30, 2026 | Extended the crossing to arbitrary distinct real slopes and proved convergence of sharp symmetric truncations for general inputs. |
| [v3.0.1](https://doi.org/10.5281/zenodo.25786130) | December 30, 2026 | Carries the full energy and counting loss through the $P=1$ argument and the final gain, clarifies local conventions and credits the sources of the methods. Theorem 1 is unchanged. |
| v3.0.2 (GitHub) | December 30, 2026 | Added maximal bounds, almost everywhere convergence, mixed sparse estimates, smooth variation and convergence on integer orbits. Section O6 quantified the collision obstruction from v3.0.1. |
| v3.0.3 (local candidate) | December 30, 2026 | Adds the Stage-1 Lean 4 library and describes its scope. The mathematical statements and proofs are unchanged from v3.0.2. |

## Stage-1 Lean 4 library for v3.0.3

The companion archive `Boundary-lean4-stage1-v303.tar.gz` includes the Lean sources, the compressed declaration export, two sets of verification logs and a statement inventory. The baseline is [the v3.0.2 source](https://github.com/zxcipo753/trilinear-hilbert-transform-exponent-two-boundary-face/blob/fa33dfc332a4a81e2706a6966713674382c5a5e9/main.tex).

The library proves Lemmas 5.1, 5.2, 5.3, P.3, A.25 and A.27. The first extraction in Proposition 5 is still needed to supply the tripling estimate. Lemmas 1.2, 4.2, 8.1, A.41 and O.1 are partially formalized. The other 113 numbered results, including Theorems 1, 2, P, 9, 11 and 12, remain open in Lean. See `SCOPE.md` in the archive for assumptions and remaining claims.

From a clean extraction, run `python3 -IB -W error check_scope.py /path/to/main.tex` with either manuscript source. This checks the distributed evidence and the correspondence table. Kernel replay is a separate procedure described in the archive.

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
