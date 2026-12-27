# The half-Ruelle entropy bound on closed Anosov manifolds

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Original public deposit](https://doi.org/10.5281/zenodo.25679614) · [Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite examples](verify.py) · [Citation metadata](CITATION.cff)

The deposit contains the Anosov theorem. The manuscript here also includes Theorem 2 on time averages and continuous Green bundles. That extension is outside the cited deposit.

## Results

Let $g^t$ be the unit-speed geodesic flow of a fixed smooth closed Riemannian manifold of dimension $d\ge 2$. Write $H_h=-h^2\Delta_g$, $L=\log(1/h)$, and let $D_\mu$ denote the mean sum of positive Lyapunov exponents, counted with multiplicities.

**Theorem 1.** If $g^t$ is Anosov, every semiclassical limit $\mu$ of normalized states with $\|(H_h-1)u_h\|_2=o(h/L)$ satisfies

$$
h_{\mathrm{KS}}(\mu,g^1)\ \ge\ \frac{D_\mu}{2}
=\frac12 \int_{S^*M}\log\left|\det(Dg^1_x|_{E^u_x})\right|\,d\mu(x).
$$

For eigenfunctions this is the inequality proposed by Anantharaman, Koch and Nonnenmacher in [the published chapter, p. 6, (9)](https://doi.org/10.1007/978-90-481-2810-5_1), numbered [(2.6) in the preprint](https://arxiv.org/abs/0704.1564). The conclusion concerns the whole measure, which may be nonergodic.

**Theorem 2.** Assume more generally that there are no conjugate points and the Green bundles are continuous. This includes all closed manifolds without focal points. For normalized $v_h$ with $\|(H_h-1)v_h\|_2=o(1)$, evolve by $U(t)=\exp(-it(H_h-1)/(2h))$. Every semiclassical limit of the expectations averaged on intervals $I_h$ with $|I_h|/L\to K\in(0,\infty]$ is an invariant probability on $S^*M$ satisfying

$$
h_{\mathrm{KS}}(\mu,g^1)\ \ge\ \frac{D_\mu}{2}-\frac{d-1}{2K}.
$$

Section 6.3 shows that the coefficient of $1/K$ is optimal as a uniform constant, using $K=1$ and curvature $-1$. For residuals $o(h/L)$ the full half bound follows from (3). For finite scaled residuals, Section 6.2 gives the separate estimate (24) along the subsequence defining the measure.

## Guide to the argument

- Sections 2–3 compare distance spheres with the unstable Jacobi tensor on entire subintervals. A single transport map carries each derivative to the endpoint, even when the wavefront contracts locally.
- Section 4 proves Proposition 1.1. The radial integration in Section 4.5 saves a factor of $\sqrt h$ in the principal term of (5). The absolute remainder still pays for all $d$ parameters.
- Sections 5–6 pair the ordered product with the freely propagated state. The derivative in (21) gives a time average. Finite partitions then recover the entropy bound.
- Section 7 constructs Anosov metrics with both curvature signs. Section 8 treats neutral directions by comparing polar tensors with one Green graph and a positive integral.

For the earlier interpolation argument and the radial construction see [Peng and Wu on negative curvature](https://doi.org/10.5281/zenodo.25679154) and [Wu and Peng on logarithmic quasimodes](https://doi.org/10.5281/zenodo.25673796).

## Reproduction

The source contains its bibliography. From this directory, with Tectonic and a cached TeX bundle, run

~~~sh
tectonic --only-cached main.tex
python3 -I -B verify.py
~~~

The script uses the Python 3 standard library with assertions enabled. A successful run prints nine PASS lines and exits with status zero.

| Check | Finite scope |
| --- | --- |
| Jacobi transfer | Seven layers and 21 subintervals, including local focusing |
| Tensor transport | A neutral slot, inhomogeneous jumps and a zero multiplier |
| Radial evolution | Two polynomial recurrences through order six in a flat three-dimensional model |
| Reflection histories | First and second derivatives for 2,046 signed paths |
| Walsh products | Weights and scalar moments for 1,364 nonempty words |
| Mixture | Entropy and expansion for a two-component model |
| Truncation | 144 choices testing absolute remainder and principal exponents separately |
| Moving final vector | Zeroth and first moments of 1,022 ordered products under a rational rotation |
| Graph coordinates | Discrete symplectic products, 16 restarts and 12 flat comparisons |

The script checks exact algebra in samples. The geometry, operator estimates, localization, entropy and limiting arguments are proved analytically.


## Lean 4 Companion Archive (v2.0.1)

The release archive `half-ruelle-anosov-lean4-v201.tar.gz` (54,560 declarations across 221 roots in Lean 4.35.0, standard axioms only) verifies the finite probability and operator entropy estimates, dual-energy divergence for nonexpanding past transfers, conditional cocycle growth, and converse tests (`rejectProjectedPrices`, `rejectEnergyConverse`) for fixed original alphabets, observation scales, and past transfers. Arbitrary block-recoding projections, geometric realization, quantization, dispersion, time averaging, and the full semiclassical Theorems 1–2 remain analytic (see `SCOPE.md`).
