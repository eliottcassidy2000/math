# Four independent trace factors in the symmetric Fermat triple sieve

**Status:** PROVED finite-field asymptotic via Legendre monodromy and the trace formula. No integer-square, representation, or primality assertion. December 10, 2026.

Let p→∞ through p≡1 mod 8, let a²=2, and write h=at. The [exact sieve formula](fermat_gap_symmetric_triples_split_trace_weil_20261210.md) for the three simultaneous square tests (including zero) is

```
8 N₃(h) = p−7 + 2 B_h + B_{2h} + D₁ + D₂ + 4T.
```

Here the B's are pair deviations, D₁,D₂ the two elliptic factors of the symmetric triple deviation, and 0≤T≤6 a root correction. Take t uniformly away from 0, ±1, ±2. The joint law of (B_h,B_{2h},D₁,D₂)/√p tends to four independent copies of the semicircle on [−2,2] with density (2π)⁻¹√(4−x²). This remains true conditional on any prescribed signs of the five characters χ(t), χ(t±1), χ(t±2). In particular the conditioning fixes the root correction T but does not change the limiting fluctuations. For any fixed sign pattern, box discrepancy is O(p^(−1/10)).

## The separation is in the degeneration sets

Scale the pair coordinates by a and the split-curve base coordinates by a². The pair curves then have branch points ±1 and −t±1 (or replace t by 2t). The D₁ cubic has roots 1,(t+1)²,(t−1)², with the fourth branch at ∞. D₂ adds zero as the fourth finite branch. Thus the families are Legendre pullbacks up to quadratic twists, using these cross-ratios:

| Factor | Legendre parameter | Finite points of nontrivial projective unipotent inertia |
|---|---|---|
| B_h | t²/4 | 0, ±2 |
| B_{2h} | t² | 0, ±1 |
| D₁ | (t+2)/(t−2) | ±2 |
| D₂ | (t+1)²(t−2)/((t−1)²(t+2)) | ±1, ±2 |

For example, for D₂ use b(c−1)/(c(b−1)) where b=(t+1)² and c=(t−1)². Its numerator minus denominator is −4, so the value 1 appears only at infinity; t=0 does not have nontrivial projective inertia. Likewise the common t factor cancels in D₁. Simple or ramified base change at a Legendre degeneration preserves nontrivial projective unipotence (a positive power of a nontrivial unipotent in characteristic zero remains nontrivial). A quadratic twist can supply scalar inertia but cannot change the displayed projective sets.

Each nonconstant separable Legendre pullback has geometric group SL₂, since a finite-index restriction of the geometric image does not change this connected closure. The lists in the final column are all distinct, hence no two factors are geometrically projectively isomorphic. [Katz’s Legendre monodromy and product criterion](https://web.math.princeton.edu/~nmk/mellin324book.pdf#page=65) give the product SL₂⁴. This is the shared method with the [marked translated Paley triangles](https://github.com/eliottcassidy2000/math/commit/658b5a6ea45c4054dff2e25131af5254c8ae6b41), but these four factors arise from rational maps of different degrees, not translations.

## Marks, moments, and the edge of the distribution

Every nonempty product of the five marks is a nontrivial tame Kummer twist, so each sign pattern has p/32+O(√p) representatives. When a probe vanishes, its root is x/a=e−jt, with e=±1 and j∈{−1,0,1}. The other probe with index k has normalized value ((k−j)t)((k−j)t+2e), whose square status depends only on the indicated mark bank. This proves the claim about T.

A nontrivial product of symmetric power characters has no geometric invariants, with or without any of the Kummer twists. Tameness at the fixed punctures and the weight bound in the compact-support trace formula give conditional error O(p^−1/2 ∏(k_i+1)) for the product of the four Chebyshev characters of degrees k_i, with at least one k_i nonzero. The trigonometric box truncation of order K in the linked Paley note gives O(1/K + K⁴/√p), hence the stated bound. Negating traces to use point-count deviations does not affect the limit.

In those same mark classes, X_p=(8N₃(h)−p)/√p therefore converges to 2Y₁+Y₂+Y₃+Y₄ for independent radius-two semicircles Y_i. Its limiting variance is 7, its fourth moment 128, and its support [−10,10]. The second and fourth moments distinguish it from both a single rescaled semicircle and a Gaussian. More precisely, the upper endpoint probability of the limiting law is

```
P(2Y₁+Y₂+Y₃+Y₄ ≥ 10−δ) ~ δ⁶ / (11520 · 2^(3/2) · π²)
as δ→0.
```

Indeed each endpoint deficit 2−Y has density u^(1/2)/π to first order; the first weighted deficit has coefficient 2^(−3/2)/π. Integration over the four-variable simplex gives Γ(3/2)⁴/Γ(7) times the product of those four density constants. The lower endpoint follows by symmetry. This is an endpoint estimate for the limiting law (take p→∞ first), not a uniform claim for arbitrarily shrinking finite-field windows. The [cup-kernel rare-event work](https://github.com/eliottcassidy2000/math/commit/d063c6ff694cf0fb62236c6bb37344e98e5ad590) and [joint cubic tails](https://github.com/eliottcassidy2000/math/commit/9d181703bbf5dce5869442eebd41ce4289a611ff) motivate keeping the law, its moments, and its rare-edge mass distinct; their models are not used in the proof.

Finite check: direct character-sum enumeration verified the exact three-probe formula for all 5,320 allowed t across p=73,257,1009,4001. The empirical second/fourth moments of (2B_h+B_{2h}+D₁+D₂)/√p were (5.689,66.468), (6.808,123.833), (7.183,139.640), and (6.661,116.515). These are finite arithmetic checks, not evidence for a uniform endpoint regime.
