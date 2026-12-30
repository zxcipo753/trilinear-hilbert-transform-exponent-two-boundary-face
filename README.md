# Crossing the Square-Integrability Threshold for the Trilinear Hilbert Transform with Arbitrary Distinct Real Slopes

Qian Peng and Peiwei Wu · v3.0.0 · 2026-12-30  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.tex) · [Finite checks](verify.py) · [Repository](https://github.com/zxcipo753/trilinear-hilbert-transform-exponent-two-boundary-face) · [Citation](CITATION.cff) · [Deposit metadata](.zenodo.json) · [Concept DOI 10.5281/zenodo.25781035](https://doi.org/10.5281/zenodo.25781035)

## Main estimate

For pairwise distinct real numbers $0,c_1,c_2,c_3$, define the symmetric principal value on Schwartz functions by

$$
T_c(f)(x)=\operatorname{pv}\int_{\mathbb R}
  \prod_{j=1}^3 f_j(x+c_j t)\,\frac{dt}{t}.
$$

Theorem 1 gives $\|T_c(f)\|_r\le C\prod_{j=1}^3\|f_j\|_{p_j}$ for an absolute $0<\eta<1/12$ whenever

$$
\max_{1\le j\le3}\frac1{p_j}<\frac12+\eta,\qquad
\frac1r=\sum_{j=1}^3\frac1{p_j}>\frac12-\eta.
$$

Here $1/\infty=0$. The gain is independent of the slopes, even for irrational ratios. The constant depends only on the exponents and the ratio of the smallest to the largest slope distance. Sharp symmetric truncations converge in $L^r$ for general inputs, with the integral quasi-norm for $r<1$.

- Every ordering of $(2,2,p)$ gives $1/r=1+1/p$ for $2\le p\le\infty$, including $(2,2,2)\to2/3$ and $(2,2,\infty)\to1$.
- Taking $1/p_1=1/2+\eta/2$ and $p_2=p_3=12$ gives a Banach estimate with $p_1<2$.
- Taking all three reciprocals equal to $(1/2-\eta/2)/3$ gives $r=2/(1-\eta)>2$.

The full exponent simplex and pointwise convergence for rough inputs remain outside the theorem. Section O6 explains why the norm bound cannot be uniform through slope collisions.

## Proof and context

Muscalu–Tao–Thiele require $k<n/2$ for a singular subspace of dimension $k$ and $n$ functions. Here $k=2$ and $n=4$. [OpenAI, entry 086](https://github.com/openai/math/blob/main/preprints/An-L3-bound-for-the-trilinear-Hilbert-transform-October-5-2026/paper.pdf) treated $(3,3,3)\to1$ for the fixed progression. Joris Roos formalized that estimate for Schwartz functions. [Bingyang Hu, arXiv:2610.39096v1](https://arxiv.org/abs/2610.39096v1) proved the open finite-input range $2<p_j<\infty$, $2/3<r<2$ in Theorem 1.1. Corollary 1.4 separately treats one infinite input with the others finite and above two when $1<r<2$. The proof here is self-contained and assumes no preprint result.

D11 preserves a power of the test level after taking real differences. P6 gives a polynomial cost in log complexity. Sections 2–3, A3, A6, A7 and A11 track inputs that change with depth. Sections 4–7 prove the local gain, Section 7.1 tracks its uniformity and Section 8 passes to the line.

## Reproducing the finite checks

Keep [main.tex](main.tex) beside [verify.py](verify.py) for the document-reference test. From the directory containing both files, run the following with Python 3 and its standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

All 19 groups passed with exit status 0. Section O7 of [main.tex](main.tex) describes the finite identities and examples tested. The analytic estimates and convergence require the proof, which has not been formally verified or independently refereed.

## Version history

| Release | Date | Scope |
| --- | --- | --- |
| [v1.0.0](https://doi.org/10.5281/zenodo.25781036) | 2026-12-30 | *Boundedness of the Trilinear Hilbert Transform on the Boundary Face with One Exponent Equal to Two* treated the faces with one input exponent equal to two or output exponent two. |
| [v2.0.0](https://doi.org/10.5281/zenodo.25782493) | 2026-12-30 | *Crossing the Square-Integrability Threshold for the Trilinear Hilbert Transform* crossed both thresholds for the fixed progression. |
| v3.0.0 | 2026-12-30 | Extends the crossing estimates to arbitrary distinct real slopes, proves convergence of sharp symmetric truncations for general inputs, and incorporates attribution clarifications, reverse transference, and updated finite checks. |

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
