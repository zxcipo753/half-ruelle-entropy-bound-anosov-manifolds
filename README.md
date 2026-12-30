# The half-Ruelle entropy bound on closed Anosov manifolds

Qian Peng and Peiwei Wu  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
December 27, 2026

[Revised source](main.tex) · [Published article and companion](https://doi.org/10.5281/zenodo.25690664)

The [published PDF](main.pdf) contains Theorems 1–3. The revised source adds Theorems 4–6 and Proposition 6.3, and retains the numbering of equations (1)–(34). Build the source to read the revised article in PDF form.

## Results

Write $L=|\log h|$, $H_h=-h^2\Delta_g$, $U(t)=\exp(-it(H_h-1)/(2h))$ and $n=d-1$. The quantity $D_\mu$ is the mean sum of positive Lyapunov exponents per unit time, with multiplicity. The geometric hypotheses are Anosov geodesic flow or, more generally, absence of conjugate points and continuity of the Green bundles.

- Theorem 1 gives $h_{\rm KS}(\mu,g^1)\ge D_\mu/2$ for eigenfunctions and normalized quasimodes of residual $o(h/L)$ in the Anosov case. The assertion concerns the whole limiting measure.
- Theorem 2 gives the same conclusion in the broader geometric setting. Averages of unit-energy states over intervals of length asymptotic to $KL$ lose at most $n/(2K)$. The loss vanishes when the ratio of length to $L$ tends to infinity.
- Theorem 3 concerns unit-energy states $R_h$ of trace one. For fixed $\tau>0$, let $r_\tau=\liminf L\,\|U(\tau)R_hU(-\tau)-R_h\|_1/2$ on the subsequence defining the measure. If this is finite, the limit is invariant under $g^\tau$ and its entropy for that map is at least $\tau D_\mu/2-nr_\tau/2$.
- For normalized pure states the loss per unit time in (5) is at most $nc/4$ for scaled residual $c=\liminf (L/h)\|(H_h-e_h)u_h\|$ with real $e_h\to1$. Proposition 6.1 proves optimality across negatively curved metrics in each dimension. It does not prescribe the optimal cost for a given metric or limit.
- Theorem 4 uses the Bures distance and the distribution of $\tau D_\nu-2h_{\rm KS}(\nu,g^\tau)$ over the ergodic components of the time-$\tau$ map. For flow-ergodic limits of pure states the residual loss improves to $nc/(4\pi)$, with optimal coefficient.
- Theorem 5 realizes any flow-ergodic probability on a smooth closed manifold at scaled residual at most $2\pi b$ in the limit, where $b$ is its largest Lyapunov exponent. Under the geometric hypotheses above this cost is exact when the entropy vanishes and $D_\nu=nb$.
- Proposition 6.3 applies the mixed-state estimate to individual factors. On a product of surfaces under the same geometric hypotheses, the exact cost for every flow-ergodic zero-entropy limit is $2\pi$ times its largest exponent, even for unequal rates.
- Theorem 6 gives a different outcome in strict negative curvature. For every $0<a<b$, a metric on a fixed closed three-manifold has a directed closed geodesic with positive exponents $a,b$ and exact cost $\pi(a+b)$. Section 6.7 constructs two lifts of this geodesic and exchanges the tangent and normal rates.

## Reading the proof

Sections 2–4 compare distance spheres with the unstable Jacobi tensor on whole orbit segments. A single transport map carries each derivative to the endpoint. The radial integral saves a factor of $\sqrt h$ in (7).

In Section 5.1 each observation shifts an auxiliary real variable. The word estimate limits propagation across an interval. Lemma 5.1 turns this fact into an inequality for a bounded observable. Testing it on a state and its translate gives the trace-distance loss. Section 5.3 gives a separate interpolation argument for interval averages. Section 6 passes to entropy and proves sharpness. In Section 6.4, translating relative to a fixed target and testing return to an interval gives the component estimate. Sections 6.2 and 6.5 follow a typical orbit and use ergodicity to select one energy with the prescribed limit. Sections 7–8 treat curvature of both signs and explain the role of continuous Green bundles.

## Companion files

The proofs in the manuscript are analytic. The finite examples and partial formalization can be read separately.

- [verify.py](verify.py) contains nine exact tests of selected identities and finite models, including the moving final vector in (27).
- [check_transfer.py](check_transfer.py) checks the inverse comparison (23) on finite truncated shifts and the sharp trace-centering factor on two-dimensional projections. These tests involve no semiclassical limits.
- [Lean 4 companion](half-ruelle-lean4.tar.gz) contains the sources, pinned dependencies, a compressed declaration export, archived checker outputs and a guide to the hypotheses. The formalized material includes Jacobi and Green matrix identities, conditional cocycle estimates and finite entropy models. The word estimate, Lemmas 5.1 and 6.2, Theorems 1–6 and Propositions 6.1 and 6.3 are outside the formalization. The proof sources and export coincide with those of the earlier companion. Its proof checks apply to that unchanged content.

## Reproduction

Build the standalone article with Tectonic in a copy of the directory to preserve the published PDF. The two finite checks need only the Python standard library.

    tectonic main.tex
    python3 -I -B verify.py
    python3 -I -B check_transfer.py

The checksums apply to the distributed files before rebuilding. Verify them with the command below from this directory. Inside the unpacked companion, the separate manifests identify the formal files and the corresponding manuscript.

    shasum -a 256 -c SHA256SUMS.txt
