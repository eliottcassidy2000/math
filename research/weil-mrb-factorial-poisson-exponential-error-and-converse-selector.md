# The shifted factorial accelerates MRB, but a converse selector is not a graph-isomorphism selector

## Exact error of the MRB Poisson average

The [archived factorial bridge](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/holtz_tournament_port_pipeline_20261203/README.md) normalizes π^(n/2)/(n−2)! to a Poisson law on n−2 of mean √π. It bounds the error on averaged MRB partial sums by O(log λ/λ) for general Poisson mean λ. Here an exact signed Laplace kernel improves that to **less than 6 e^(−λ)/λ²** for λ>0. For the arithmetic-independent choice λ=60 this is less than 1.5·10^−29, without any assertion that 60 evaluates MRB. The actual shifted factorial weights correspond to √π, not to 60.

Write a(n)=exp((log n)/n)−1, S_j=∑_(n≤j)(−1)^n a(n), C=lim S_j, and A_λ=E[S_(P+2)] for P Poisson(λ). Use the kernel k(t)=−log t−γ, where γ is Euler's constant. By differentiating the Gamma integral in its order,
```
∫₀∞ e^(−s t) k(t) dt = log(s)/s     (s>0).
```
On the positive half-line let K=∑_(j≥1) k^{*j}/j!, with convolution on that half-line. For every s>0 this converges absolutely in weighted L¹ with weight e^(−s t): the jth norm is at most ||e^(−s t)k||_1^j/j!. Its Laplace transform at s is exp(log(s)/s)−1. This is an ordinary signed integral, distinct from the [archived MRB deformation with bounded frequency support](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/mrb_signed_laplace_zero_geometry_20261210.md).

For each integer m≥0, sum the alternating geometric factors starting at n=m+3:
```
C−S_(m+2) = (−1)^(m+3) ∫₀∞ e^(−(m+3)t) K(t)/(1+e^(−t)) dt.
```
Finite alternating geometric sums are uniformly bounded by 2, so dominated convergence applies in weighted L¹. Poisson averaging now uses E[(−e^(−t))^P]=exp(−λ(1+e^(−t))). The exact error is
```
C−A_λ = −e^(−λ) ∫₀∞ e^(−3t) K(t) exp(−λe^(−t))/(1+e^(−t)) dt.
```
The surprise compared with the unsigned remainder bound is the e^(−λ) factor from retaining the alternating sign. Since u²e^(−λu)≤4/(e²λ²) for u≥0, the absolute error is at most e^(−λ)·4/(e²λ²)·||e^(−t)K||₁. The input norm ||e^(−t)k||₁ is less than 2+e^(−1): bound −log t on (0,1) by its integral without the exponential weight, log t on (1,∞) by t−1, and use γ<1. Hence ||e^(−t)K||₁≤exp(||e^(−t)k||₁)−1<10, giving the claimed bound. More generally a fixed 0<ε<3 gives O_ε(e^(−λ)λ^(−3+ε)) by putting e^(−εt) in the norm.

There is also a separate literal −1/12 in this same factorial observer: Stirling's correction yields the modal mass e^(−m)m^m/m! = (2πm)^(-1/2)(1−1/(12m)+O(m^(-2))) for positive integer mean m. See [DLMF Stirling expansion](https://dlmf.nist.gov/5.11). That coefficient is not the limiting MRB constant, nor a modular Euler characteristic. The factorial normalization, alternating Poisson transform and Stirling correction are three distinct operations, linked by explicit formulas.

## What the Lean link actually blocks

The [linked Lean theorem](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L27-L40) states the existence of a complete decidable first-order graph theory with countably many complete types of each finite arity, infinite models of graph diameter three, and a decidable universal–existential axiomatization. Its natural-number model space has exactly ℵ₁ isomorphism types; every nonempty perfect subset of that space has two different but isomorphic models. It is a counterexample to a perfect-transversal conclusion under those hypotheses. The statement is source-read here, not a new Lean kernel replay.

Compare the elementary exact result for the converse observer. If τ is a fixed-point-free continuous involution on a compact zero-dimensional Hausdorff space, there is a clopen selector for the τ-orbits. For each x choose a clopen neighborhood U around x disjoint from τU by separating x and τx. Finitely many saturated sets U∪τU cover the space. Subtract earlier saturated sets to disjointify this cover; in each invariant piece select its intersection with the original U. The union gives the selector. If the space is perfect and nonempty, the selector is perfect. With fixed points allowed, even in a noncompact zero-dimensional perfect Hausdorff space there is a nonempty perfect subset of pairwise τ-inequivalent points: if anything moves, any nonempty clopen U disjoint from τU works, and if nothing moves use the entire space.

This makes the carrier loss explicit. Arc reversal (on a finite isomorphism-class slice, or as a continuous involution on the labeled tournament space) generates only fixed points and pairs. The graph-isomorphism relation in the Lean construction is not the orbit relation of such an involution. A good finite reversal count or a decidable local fragment does not produce the missing topological selector. Likewise the [polyomino chirality calculation](https://github.com/eliottcassidy2000/math/blob/ed57e95290b44438dacbb74e83d4a4fb7e29bc05/research/weil-level-five-polyomino-chirality-and-bernoulli-hull-correction.md) computes a specific finite quotient and its critical value, not a transfer of the Lean theorem to polyominoes.
