Archive: https://doi.org/10.5281/zenodo.25679614 (Concept DOI: https://doi.org/10.5281/zenodo.25679613)

# The half-Ruelle entropy bound on closed Anosov manifolds

Qian Peng and Peiwei Wu · December 27, 2026  
Correspondence to [Qian Peng](mailto:z5682221@gmail.com)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Citation metadata](CITATION.cff)

## Theorem

Let the unit-speed geodesic flow $g^t$ on a smooth closed Riemannian manifold of dimension $d\ge 2$ be Anosov. Fix the metric. For every semiclassical limit $\mu$ of normalized states with $\|(-h^2\Delta_g-1)u_h\|_2=o(h/\log(1/h))$, Theorem 1 proves

$$
h_{\mathrm{KS}}(\mu,g^1)\ \ge\ \frac12 \int_{S^*M}
\log\left|\det(Dg^1_x|_{E^u_x})\right|\,d\mu(x).
$$

This is the inequality proposed by [Anantharaman, Koch and Nonnenmacher, equation (2.6)](https://arxiv.org/abs/0704.1564), written with the forward unstable determinant. It includes Laplace eigenfunctions and applies to the total entropy of a possibly nonergodic limit. A componentwise bound, a strict gain above half and residuals of fixed positive logarithmic width lie outside the claim.

## Guide to the proof

The [strictly negative curvature predecessor](https://doi.org/10.5281/zenodo.25679154) uses pointwise convexity of distance spheres. Here an individual step can contract a wavefront. Sections 2 and 3 compare the polar and unstable Jacobi matrices on every subinterval, then transport each derivative from its time of creation to the endpoint. The two endpoint factors in (7) prevent a loss at each observation.

Section 4 proves the phase-space word estimate (4) at every fixed multiple of logarithmic time. Section 5 interpolates ordered powers and differentiates once to recover a single expectation. Section 6 approximates finite orbit names on a fixed alphabet and passes to metric entropy. Section 7 constructs Anosov metrics with both curvature signs.

## Reproduction

The LaTeX file contains its bibliography. From this directory, with Tectonic and a locally cached TeX bundle, run

~~~sh
tectonic --only-cached main.tex
python3 -I -B verify.py
~~~

The script uses the Python 3 standard library and exact rational or integer arithmetic. Run with assertions enabled. A successful run prints seven PASS lines and exits with status zero.

| Test | Scope |
| --- | --- |
| Jacobi transfer | Seven sampled layers and 21 subintervals, including noncommuting factors and a decrease in polar area |
| Tensor transport | A radial slot, scalar jumps including zero, and inhomogeneous terms |
| Radial evolution | Direct polynomial evolution versus normalized transport through order six in flat dimension three |
| Reflection histories | The first two derivatives for 2,046 signed paths |
| Walsh products | Site contractions and scalar moments for 1,364 nonempty two-site words, with norm checks on revisits |
| Mixture | Entropy and expansion for two components at five fixed lengths |
| Truncation | 144 parameter choices for the remainder order and interpolation exponent |

These are finite consistency checks. The script does not prove the geometric estimates, control a semiclassical remainder or establish the limiting entropy inequality. The proof is analytic throughout.
