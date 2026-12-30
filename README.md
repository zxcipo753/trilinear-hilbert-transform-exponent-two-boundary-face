# Boundedness of the Trilinear Hilbert Transform on the Boundary Face with One Exponent Equal to Two

Qian Peng and Peiwei Wu  
December 30, 2026 · Release 1.0.0  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

For the symmetric principal value

$$
T(f_1,f_2,f_3)(x)=\operatorname{pv}\int_{\mathbb R}
 f_1(x+t)f_2(x+2t)f_3(x+3t)\,\frac{dt}{t},
\qquad \frac{1}{r}=\sum_{j=1}^3\frac{1}{p_j},
$$

the manuscript proves the product norm estimate on Schwartz inputs in two cases.

- One input exponent is two. Both remaining exponents are in $(2,\infty]$ and at least one is finite. The range includes $2/3<r<1$, $r=1$ and $1<r<2$.
- The output exponent is two and all three input exponents are in $(2,\infty]$.

Examples include $(2,3,3)\to6/7$, $(2,4,4)\to1$, $(2,8,8)\to4/3$ and $(6,6,6)\to2$. The corresponding discrete estimates hold for finitely supported sequences on the integers.

Inputs below two, two simultaneous critical exponents and the full $K=2$ Banach simplex remain open here.

## Reading the proof

The complete manuscript is in `main.tex`. It contains the analytic arguments and its bibliography. The proof uses a summable improvement over the square root of the density of a set on each tree.

| Location | Argument |
| --- | --- |
| Sections 1–2 | Local forms, charts and the common hypotheses for detection, predictors and projected forms |
| Sections 3–5 | Fixed multipliers, successive fits, delayed projections and absorption of the finite-depth constant |
| Sections 6–8 | Reduction to the line, rank summation, principal values and discrete transfer |
| Section 9 | Row estimates for projections refitted on a tree and delayed replacement |
| Sections 10–11 | Reduction of stronger power bounds to signed sums and a separate bound for ordinary phases |
| Section D | Detection using an $L^2$ residual, one $L^q$ opponent and two $L^2$ opponents |
| Section P | A single predictor list for two fixed charts across all relevant lengths |
| Section A | Projected form estimate for unrestricted charts on the original block of depths |
| Section S | Sharpness of the capped resonance bound and failure of uniform conversion on the birth interval |

The obstructions concern methods of estimation. The capped sum of individual resonance moduli can be of order $\delta^{2/3}$ when the signed sums have order $\delta$. A fixed chart complexity also allows arbitrarily large costs for approximation on the birth interval by ordinary quadratic phases.

## Finite verification

Run the following command from the directory containing this file with Python 3.9 or later. It uses only the standard library.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The program prints a line for each successful test and finishes with `Passed 25 finite tests.` An assertion failure gives a nonzero exit status. The checks cover finite projection identities, graph and frequency counts, band selection, exponent arithmetic and the resonance example. Randomized examples use fixed seeds. The resonance test checks the two integer equations exactly and evaluates the complex Fourier sums in double precision for $K=2,4,8$. The tests do not certify the uniform analytic estimates or the limiting arguments.

## Citation

[Citation metadata](CITATION.cff) and [preprint metadata](.zenodo.json) accompany the [repository](https://github.com/zxcipo753/trilinear-hilbert-transform-exponent-two-boundary-face).
