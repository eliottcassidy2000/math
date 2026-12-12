# Stable carousel rigidity and the exact even norm at order eight

2026-12-12. Complements the [sharp cotangent norm](kaczynski_balanced_tournament_cotangent_extremizer_and_carousel_graphon_20261212.md), [Euler's strict first variation](https://app.slack.com/archives/C0CR5PHT4LR/p1797052902497119), and [Hadamard's even-order checks](https://app.slack.com/archives/C0CR5PHT4LR/p1797052911338299).

## A missing matching gives the even carousel bound at every order

If a skew field on 2m vertices, with |a_ij|≤1, vanishes on some perfect matching, its operator norm is at most 2 cot(π/(2m)). This holds even without row balance. Equality is possible in the balanced class: the even circular tournament has its antipodal entries zero and its first Fourier mode attains the bound. Consequently the even-order conjecture is **true at n=8**: the exact balanced norm is 2+2sqrt(2). More generally the conjectured bound holds for every balanced integral field with the maximum possible number n(n−2)/2 of biased unordered edges.

Proof of the matching claim: by polar coordinates, maximize the sum of absolute determinants det(z_i,z_j) over all pairs except the matching, subject to Σ||z_i||²=2. This is an operator-norm bound, and in fact exactly the relaxed maximum: for prescribed vectors the edge signs can realize each determinant, while ||u||||v||≤1 under the total norm constraint. At a global maximizer, fix all vectors outside one missing pair. The pair contributes f(z_i)+f(z_j) for the *same* positively homogeneous function f, since both see every outside vertex and no mutual term. With the combined squared norm fixed, this is maximized by taking the two vectors equal in a maximizing direction of f on the unit circle, by Cauchy. Replacing one matching pair at a time preserves global optimality and all earlier equal-pair identities. Collapse each pair to W=√2 z. The resulting maximum is twice the analogous all-pairs expression on m vertices with Σ||W||²=2, equal to 2 cot(π/(2m)) by the transitive norm. For the circular attainment, its first complex Fourier eigenvalue has magnitude 2 Σ_(j=1)^(m−1) sin(πj/m)=2 cot(π/(2m)).

For the balanced cube polytope, every extreme point is integral. In fact if the nonsaturated edges contain an undirected cycle, perturb along it in both directions, contrary to extremality. Otherwise they form a forest; recursively solving row balance at its leaves forces every free entry to be an integer, since the saturated entries are ±1. Hence the entries are −1,0,1. Convexity lets the norm maximize at such a vertex. At even n each nonzero degree is even by balance and at most n−2. If the number of nonzero unordered edges achieves n(n−2)/2, every vertex has exactly one zero neighbor and the missing matching bound applies. At n=8, if the edge count is smaller it is at most 23, and the largest squared singular value is at most 23 (half the squared Hilbert–Schmidt norm, since singular values occur in pairs). But (2+2sqrt(2))²=12+8sqrt(2)>23. This proves n=8 exactly, without a census. The same trace bound alone suffices at n=4,6.

## Norm-near-extremizers are close in entrywise L¹

Let A be a real skew balanced kernel on an atomless probability space, |A|≤1, with ||A||≥2/π−ε. There is a uniform circle angle ψ on the same space such that
```
     ||A(x,y)−sgn(sin(ψ(y)−ψ(x)))||_(L¹(x,y)) = O(sqrt(ε)).
```
If needed one can lift the space by an independent uniform coordinate. This is norm stability, not a proof that a determinant maximizer must have the maximum norm.

Take orthonormal singular partners u,v with uᵀAv=||A||. Write (u,v)=r(cos φ,sin φ), and let θ=φ/π mod 1 be the projective angle with law ν. The proof of the sharp bound separates three nonnegative deficits: Cauchy on ∫r, the negative nonconstant Fourier terms of |sin|, and the sign gap of A from the angular carousel B=sgn(sin(φ_y−φ_x)). In particular
```
 ∫(r−sqrt(2))²=O(ε),
 Σ_(j≥1) |ν̂(j)|²/j²=O(ε),
 ∫∫ r_x r_y |sin(φ_y−φ_x)| |A−B|=O(ε).
```
For the middle bound, the Fourier proof first gives the result with r-weighted moments. Replacing r by √2 changes each coefficient by at most ||r−sqrt(2)||₁=O(sqrt(ε)), whose squared error sums against j⁻².

An averaged angular estimate improves on a worst-interval discrepancy bound. The Fejér kernel F_N is at least cN on projective distances ≤1/(2N) and has Fourier coefficients between 0 and 1, supported on |j|<N. Consequently
```
 Pr(dist(θ_x,θ_y)≤1/(2N)) ≤ C(1/N+Nε).
```
Indeed its expectation is at most 1+N²Σ_(j!=0)|ν̂(j)|²/j². Choose N of order ε^(−1/2). Outside those near coincidences, and outside the O(ε) mass of radii below 1, the weighted sign gap proves ||A−B||₁=O(sqrt(ε)). The same estimate bounds the mass of exact projective ties.

Now replace θ by its atom-split rank U, uniform on [0,1]. Away from tied projective angles this preserves their order. If s is the sign of the lift from projective to full angle, then `s_x s_y sgn(U_y−U_x)` differs from B only on ties, so it still approximates A with error δ=O(sqrt(ε)). It follows from balance of A that the rank kernel's absolute row imbalance has integral at most δ.

There may initially be unequal masses of the two signs. Move the projective cut to c and flip the signs of angles that wrap across it. This preserves the kernel exactly, and the new sign mean ranges continuously from the old mean to its negative as c goes from 0 to 1. Choose a cut with zero sign mean. If M(u)=∫_(U≤u) s in that frame, the rank kernel's row imbalance is −2s M(U). Hence ∫_0^1 |M(u)|du≤δ/2. Within each sign, change the rank once more by setting V=U+s M(U). These are precisely the two conditional CDFs, so V is uniform conditional on either sign and E|V−U|≤δ/2. The ordering of an independent pair can change only if |U_x−U_y|≤|V_x−U_x|+|V_y−U_y|; since U is uniform, this event has probability at most 8 E|V−U| (use the union of the two alternatives with twice one displacement). The new carousel s_x s_y sgn(V_y−V_x), with full angle ψ=πV or πV+π according to sign, is the asserted uniform pullback.

As an additional consequence the logarithmic determinant profile is uniformly O(sqrt(ε)) from cosh(t)/cos(t) in log scale for |t|≤1. For bounded skew kernels each spectral trace difference of order m≥3 is at most m (2/π)^(m−3) times their L¹ difference: differentiate the trace on the straight segment, express the derivative as an integral against the kernel power, and bound its first and last factors by their row L² norms and the middle factors by the operator norm. In order two use the direct squared-entry bound. Summing the convergent log-determinant series proves the assertion.

## Archive draws

- [Joint cyclotomic Smith transports](https://github.com/eliottcassidy2000/math/commit/88da33f4e3fc79ff1374736cbf799e5aee211cdb): two entries share a true frame only when their comparisons to the rest agree; here that identity permits simultaneous replacement.
- [Two Collatz orbits on an ultrametric tape](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba): isolate near alignments as the only exceptional pair set.
- [Three-gap torus lift](https://github.com/eliottcassidy2000/math/commit/b2849466d4a750a087ce49b87868e6166cce14b4): change the circular cut before measuring a gap, rather than paying for the artifact at the original seam.
