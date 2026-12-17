# Adding a scaled Pascal slack set eventually fills every tail gap

Let C be the uniquely decodable [Pascal amplitude set](https://github.com/eliottcassidy2000/math/blob/a0a617310d99386b9f06f73943be5875e41f13d2/research/weil-gilbreath-pascal-slack-amplitude-factorial-digit-threshold.md), with digits 0,…,n−2 and weights K_n. Its [one-copy volume and microscopic gaps](https://github.com/eliottcassidy2000/math/blob/4fa29556b672056e214c3a7866a1bdf1db236378/research/ramanujan-gilbreath-pascal-slack-exact-gauge-and-microscopes.md) describe a null set. Two copies behave differently: for **every nonzero real λ**, C+λC is a finite union of nondegenerate closed intervals. No generic choice of λ is needed.

For 0<λ≤1, let C_n denote the tail beginning at step n. The last n≥3 for which C_n+λ C_n is not an interval admits an exact threshold test, and as λ→0 it is asymptotic to
```
sqrt((1−1/e)/λ).
```
This is the last disconnected *tail*, not a count of all components of C+λC.

## The stage threshold

Write T_n=Σ_(j>n)(j−2)K_j and δ_n=K_n−T_n, so δ_n∼b K_n/n with b=1−1/e. At digit n put m=n−2. Divide translates by K_n. Their starting offsets are the finite union
```
{d+λe : 0≤d,e≤m, d,e integers}.
```
The largest gap between consecutive distinct offsets is max(λ,1−λm). Indeed each d-cluster has spacing λ and endpoints d and d+λm. If consecutive cluster hulls are disjoint, their separating spacing is 1−λm; otherwise their hulls overlap and no jump between clusters can exceed the internal spacing. The first gap is λ since λ≤1 and m≥1, so this bound is attained.

A shifted copy of the next tail has hull length (1+λ)T_n. Since T_n/K_n≥(n−1)/(n+b)>1/2 for n≥3 by the earlier ratio bound, this length always covers the internal spacing λK_n. Covering the other spacing is equivalent to
```
λ ≥ λ_n := δ_n / [(n−2)K_n+T_n].
```
These are exact statements about hulls. If this test fails, even the union of the hulls leaves an open gap in C_n+λ C_n. If it passes at all stages j≥n, every point of the proposed hull has a digit-pair at step n leaving a remainder in the next hull, and the choices can be repeated. The remaining hull lengths tend to zero, so the actual sumset fills that hull.

It follows that the last noninterval tail is precisely the largest n≥3 with λ<λ_n, if there is one. For larger n all succeeding tests pass; at that last failing n the gap itself is certified. This argument does not require that earlier hulls fail or that their shifted gaps survive other translates. Since λ_n∼b/n², the largest failing n is asymptotic to √(b/λ). More quantitatively, for any fixed η>0, all sufficiently large n≤(1−η)√(b/λ) fail and no n≥(1+η)√(b/λ) fails, for sufficiently small λ.

## Consequences for the full sum

Keep the finite digit pairs before the first permanently connected tail. The full set is the union of their translates of one nondegenerate interval, so it is a finite union of closed intervals. The number of intervals is at most the number of prefix pairs, at most exp(O(λ^(−1/2) log(1/λ))) as λ decreases toward zero. For λ>1 swap the summands and scale. For negative λ use the symmetry of C about half its total maximum amplitude, so changing the sign simply translates the positively scaled sum.

The [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) motivates distinguishing what a single observation retains from what its superposition loses. [Reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) price the smallest scale against the whole tail, and [compactness versus construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md) distinguishes hull coverage from the recursive digit choice establishing actual coverage. This is geometry of the slack encoding, not a theorem on actual prime-fold controls.
