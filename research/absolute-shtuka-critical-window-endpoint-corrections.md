# Two marked endpoint corrections refine the whole critical period window

The [critical 1/k window](./absolute-shtuka-affine-orbit-critical-window.md) gives an exponential tilt on the unit interval, and [Euler's critical constant](./absolute-shtuka-critical-orbit-count-constant-term.md) gives the next term at λ=0. They combine to a two-term expansion of **every smooth period statistic, uniformly across the window**. The same two Smith boundary constants work at every bounded λ; one picks up an explicit factor p^λ.

Use the same assumptions: the near-identity defect Q≠0 has an integral affine zero, its linear part has rank b≥1, its Haar valuation W has tail C p^(−bw) from w_0 onward, and the small modulus full return order is N=u p^s. At precision k let P_k be the period and J_k=v_p(P_k). Put γ=b+λ/k, a=λ log p, and A=C(1−p^(−b)). For a C² test f on [−1,1], define the **unnormalized** shifted-period statistic
```
Z_k(f)=u^γ p^[γ(s+k)] E[P_k^(−γ) f((J_k−s)/k)].
```
Let L be the initial-shell constant
```
L=Σ_(w<w_0) p^(bw) Pr(W=w) − A w_0,
```
and let R be u^b times the sum of Euler's small-period and missing-tame boundary corrections in the cited result. Then uniformly for λ in a fixed compact set,
```
Z_k(f) = A k ∫_0^1 e^(a x) f(1−x) dx
       + L f(1) + e^a R f(0)
       + (A/2)[f(1)−e^a f(0)]
       + O(||f||_(C²)/k).
```
Thus the first correction is carried by the *two endpoints* as signed masses, not by a new interior density. Dividing by the same formula with f=1 gives the corresponding order-1/k correction to normalized expectations. At λ=0,f=1 it reduces to Euler's constant term (the finer exponential remainder there still applies).

## Proof

**Baseline.** Treat the tame period as u on W=w<k. The scaled weight is p^(γw)Pr(W=w), and (J_k−s)/k=1−w/k. In the geometric range it is A e^(a w/k). Expand the left Riemann sum by one endpoint term, giving the integral and A/2 times the first sample minus the missing terminal sample. The finitely many shells below w_0, compared to extending the geometric sum down to w=0, give L f(1)+O(||f||_(C¹)/k).

**Small-period boundary.** The deep shell W≥k consists exactly of periods n dividing N. At each such n, the fixed-period Smith count after scaling p^(bk) has the limiting coefficient L(n) from the [supercritical exact law](./absolute-shtuka-supercritical-affine-orbit-limit.md), with exponentially small error. Multiplication by the remaining scaling is
```
u^γ p^(γs) p^[(γ−b)k] n^(−γ) f((v_p(n)−s)/k).
```
Here p^[(γ−b)k]=e^a. All other factors differ from their λ=0, f(0) values by O(||f||_(C¹)/k), since n lies in a fixed finite set. This gives the first part of e^a R f(0).

**Missing tame boundary.** Expand (u/tame)^γ as a multilinear polynomial in the indicators that nontrivial tame blocks vanish modulo p^k; its finitely many coefficients are analytic in γ. For a nonempty subset I, use d_I and r_I for its dimension and defect rank. If r_I<d_I, the total vanishes exponentially up to a polynomial factor in k, uniformly in bounded λ, by Euler's geometric estimates with γ−b=λ/k. If r_I=d_I and the complement has positive defect rank, the nonnegligible part is indexed by t=k−w≥1 with weights proportional to
```
e^a p^[-(r_I+λ/k)t] f(t/k).
```
The omitted nongeometric low shells are exponentially small. Since r_I≥1, the geometric weights have a bounded first moment uniformly, so replacing the coefficient by its value at b, p^(−λt/k) by 1 and f(t/k) by f(0) incurs O(||f||_(C¹)/k). The resulting sum is precisely Euler's missing-tame constant, multiplied by u^b e^a f(0). With zero complement rank this branch has no W<k shells. This accounts for all corrections.

**Check.** At odd p for T(x)=(1+p)x, A=p−1, L=−(p−1), R=p. Then the two-endpoint expansion gives the large-k expansion of the exact sum (p−1)Σ_(w=1)^(k−1)e^(a w/k)f(1−w/k)+p e^a f(0). In particular the +1 in the critical orbit count really is a net boundary mass.

## Archive connections

- [Finite-order endpoint tapers](./real-power-finite-taper-orientation-parity.md) show that the first endpoint term is sensitive to the weighting rule even when the interior limit is unchanged. Here the Euler–Maclaurin term and actual Smith boundary masses are distinct.
- [Holonomy tomography](../05-knowledge/results/session170_holonomy_homotopy_20261103/holonomy_code/NOTE.md) retains specific low-order readouts instead of only a numerical threshold. Here the missing-tame correction is likewise restricted to named full-rank blocks.
- [Taxicab tournament geometry](../04-computation/taxicab_tournament_s339.py) keeps a marked orbit coordinate before taking a common distribution; in this statistic the shift by s keeps the two boundary coordinates fixed as k varies.

This is an exact local statistical refinement, not global arithmetic descent.
