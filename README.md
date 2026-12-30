# Crossing the Square-Integrability Threshold for the Trilinear Hilbert Transform

Qian Peng and Peiwei Wu · December 30, 2026 · v2.0.0  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Citation metadata](CITATION.cff) · [Concept DOI 10.5281/zenodo.25781035](https://doi.org/10.5281/zenodo.25781035)

This work was formerly titled *Boundedness of the Trilinear Hilbert Transform on the Boundary Face with One Exponent Equal to Two* in [v1.0.0, DOI 10.5281/zenodo.25781036](https://doi.org/10.5281/zenodo.25781036). The present range contains both earlier faces, with one input exponent equal to two or with output exponent two, and crosses both thresholds.

## The estimate

For Schwartz functions on the line, take the symmetric principal value

$$
T(f_1,f_2,f_3)(x)=\operatorname{pv}\int_{\mathbb R}
    f_1(x+t)f_2(x+2t)f_3(x+3t)\,\frac{dt}{t}.
$$

Theorem 1 gives $\|T(f_1,f_2,f_3)\|_r\le C_{\mathbf p}\prod_j\|f_j\|_{p_j}$ for some absolute $0<\eta<1/12$ whenever

$$
\frac1{p_j}<\frac12+\eta\quad(1\le j\le3),\qquad
s=\sum_{j=1}^3\frac1{p_j}=\frac1r>\frac12-\eta .
$$

We set $1/\infty=0$ and use the integral quasi-norm for $r<1$. The same bounds hold for finitely supported sequences on the integers, with a sum over nonzero integers $n$ and kernel $1/n$.

| Inputs | Consequence |
| --- | --- |
| $1/p_1=1/2+\eta/2$ and $p_2=p_3=12$ | An open Banach neighborhood with $p_1<2$ and $1/r=2/3+\eta/2$ |
| $(2,2,p)$ in any order, $2\le p\le\infty$ | $1/r=1+1/p$, including strong bounds at $(2,2,2)\to2/3$ and $(2,2,\infty)\to1$ |
| $1/p_j=(1/2-\eta/2)/3$ for each $j$ | $r=2/(1-\eta)>2$ |

No numerical value of $\eta$ is asserted. The full $K=2$ simplex and $(3/2,12,12)\to6/5$ remain open here.

[OpenAI, entry 086](https://github.com/openai/math/blob/main/preprints/An-L3-bound-for-the-trilinear-Hilbert-transform-October-5-2026/paper.pdf) of October 5, 2026, proves $(3,3,3)\to1$. [Joris Roos](https://github.com/roos-j/lean-trilinearht) formalized this bound in Lean. [Bingyang Hu, Theorem 1.1](https://arxiv.org/abs/2610.39096v1) established the open region $2<p_j<\infty$, $2/3<r<2$, including the quasi-Banach interval $2/3<r<1$. The manuscript proves its estimates without assuming a prior bound for this transform or a signed first-fit estimate.

## Reading the proof

The local theorem in Section 1 gains a fixed power over the square root of each of up to three support densities. The absolute value is taken after integration on a cell. The proof treats two difficulties separately. A short fit can contain phases that are too complicated to expand directly. Two inputs supported on small sets can also have joint operator norm of order one after square normalization.

| Location | Argument |
| --- | --- |
| Sections 2–3 | Use the first projection as an input to a new fit. Keep the source at its decision depth in (3.6) and absorb the constant at finite depth. |
| Section 4 | Treat small positive pairs and deduce the signed first-fit estimates. |
| Sections 5–7 | Extract a set with small difference set, use a second row test and pack the affected descendants. Induct on untreated pairs. |
| Section 8 | Realize the kernel, sum the input ranks in the Banach and quasi-Banach ranges, take principal values and transfer to the integers. |
| Section 9 | Separate the loss at one Fourier index from the failure of a uniform small-pair estimate. |
| Appendices R and D | Prove the projection row bound and two detection estimates with different dependence on accuracy. |
| Appendices P and A | Construct a common list for two fixed charts and prove the projected four-point estimate. |

## Reproducing the finite checks

From this directory, use Python 3.8 or later. The program needs only the standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

A successful run ends with `Passed 33 finite test groups.` Failure of an assertion gives a nonzero exit status.

The first seven groups cover 41 projection identities with varying sources, 144 increment expansions, 24 slot orders, 120 prime-grid trace and row examples, 255 finite supports, 31 cells for deletion identities and 18 sample parameter choices. The next group checks the exponent examples, strict boundaries and rank-summation arithmetic. The other 25 groups test finite projections, graph and frequency counts, selection of heights and bands, and related identities. Random samples use fixed seeds.

The projection, counting and exponent checks use exact arithmetic. A supplementary resonance example checks its integer frequency equations exactly and evaluates finite Fourier sums in double precision for $K=2,4,8$. This numerical example is separate from the two analytic examples in Section 9. The program does not verify the uniform estimates, the limiting arguments or the value of the gain.

The [repository](https://github.com/zxcipo753/trilinear-hilbert-transform-exponent-two-boundary-face) retains its original address. [Deposit metadata](.zenodo.json) describes the preprint.
