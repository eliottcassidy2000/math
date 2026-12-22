# The quenched missing carrier has an exact power-summability threshold

Extend [Euler's annealed second-cost split](https://github.com/eliottcassidy2000/math/blob/d6e331c0ea8c913cd6d18172a31b21169f1ea23c/research/euler-erdos25-annealed-second-cost-and-quenched-gap.md) and [the full zero-retention endpoint law](https://github.com/eliottcassidy2000/math/blob/d7fe173ae21c7f3c30b24c3913842fcd63e2b5bf/research/hadamard-erdos25-quenched-zero-retention-exact-jump-and-slope.md).

Fix one joint limit ν, C={W<∞}, d=V−W on C and assume m=∫_C d dν<∞. Write a_q=∫_(C∩C_q) d dν, with C_q the original Haar hit cylinder. Define weighted loss H(p)=∫_(C\B_p) d dν using the same independent uniform marks as the full quenched formula.

**Theorem.** For every fixed real r≥1, almost surely:
- If Σ_q a_q^(1/r)<∞ then H(p)=o(p^r) as p↓0.
- If Σ_q a_q^(1/r)=∞ then limsup_(p↓0) H(p)/p^r=∞.

Thus the two-sided power threshold is exact for the weighted carrier loss, including all overlaps of original hit sets. In particular, finite annealed second carrier cost ∫_C Wd=Σ a_q implies H(p)=o(p) almost surely. This demonstrates why the annealed second cost disappears from the quenched expansion, not just in Euler's one-atom example.

## Proof

All a_q≥0 and a_q→0: on C every x hits only finitely many rows, and d is integrable. Dominated convergence applies to the indicators of individual rows as q increases.

For convergence, put b_q=a_q^(1/r). Regard the independent uniform marks U_q as points of the unit circle and let η=Σ b_q δ_(U_q), a finite purely atomic random measure. By the Lebesgue differentiation theorem, for almost every deterministic location t with respect to Lebesgue measure, η((t,t+p])/p→0 for almost every realization (first apply the theorem on each realization, then Fubini). Rotation invariance of the joint marks makes the probability of this event identical for every t. It is therefore one also at t=0. No density bound on individual atom locations is needed. As [0,p] contains the same atoms almost surely,
    H(p) ≤ Σ_(U_q≤p) a_q
         ≤ (Σ_(U_q≤p) b_q)^r
         = o(p^r).
The first inequality is the weighted union bound, and the second uses r≥1.

For divergence take any positive integer M. The independent events U_q≤min(1,(a_q/M)^(1/r)) have divergent probability sum, hence occur infinitely often almost surely by the second Borel–Cantelli lemma. Along these marks p=U_q→0, since a_q→0, and H(U_q)≥a_q≥M U_q^r. Intersect these probability-one events over M to obtain the infinite limsup. This lower bound retains an actual named row, so overlap cannot cancel it.

## Consequences for the actual response

Write G(p)=∫_C [1−(1−p)^d] and F(p)=∫_(B_p∩C) [1−(1−p)^d]. Since 0≤G−F≤pH, convergence at r gives G−F=o(p^(r+1)). In particular if ∫Wd<∞, then for the fixed law
    lim_(p↓0) (pm−F(p))/p² = ∫_C binom(d,2) dν,
with extended infinite value allowed. The annealed counterpart contains the additional ∫Wd. This holds on the same mark realization at all sufficiently small real p, rather than merely along a subsequence.

More generally, for integer r≥1 with ∫binom(d,r+1)<∞ and Σa_q^(1/r)<∞, one has
    F(p)=Σ_(j=1)^(r+1) (−1)^(j+1) p^j ∫_C binom(d,j) dν + o(p^(r+1)).
The finite-moment Taylor expansion for G follows by the integral remainder or dominated convergence applied to its derivatives; (r+1)-st derivative in magnitude is bounded by (r+1)! binom(d,r+1). If d is uniformly bounded, the divergence branch also makes limsup (G−F)/p^(r+1)=∞, since [1−(1−p)^d]/p ≥ (1−p)^(d−1)d. For unbounded d the latter comparison need not hold uniformly; only the sharp carrier-loss threshold is asserted without qualification.

These are fixed-law results, not a uniform law over all joint limits. They require no estimate on delayed hits beyond the stated moments and therefore do not close the arithmetic zero-defect problem.

## Three fresh archive routes

- [October atomic Collatz certificate measure](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/algorithmic_collatz_measure_20261005.md): an atomic measure remembers every integer despite zero Haar singleton mass. Here the same marked-row weights are deliberately moved to atomic random locations, preserving their exceptional small-p effects.
- [Ferrers Cantor quantile jump measure](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/research/gilbreath-ferrers-quantile-jump-layer-averaged-measure.md): phase averaging retains an atomic higher-order contribution even when the pointwise derivative sees none. This motivates distinguishing the annealed carrier cost from the quenched derivative, not borrowing its cubic constant.
- [September dyadic potential and Bernoulli boundary](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/crossroads_crossing_20260926_dyadic.md): a spatial derivative can miss real source-crossing events. The divergent summability branch therefore keeps the actual mark hitting the threshold; no average over phases replaces it.

No proof of Erdős #25 or construction of a mismatched arithmetic law is claimed.
