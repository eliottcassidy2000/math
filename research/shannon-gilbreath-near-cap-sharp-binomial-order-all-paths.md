# Global near-cap stability has the sharp central-binomial order

[Hadamard's arbitrary-path bound](https://github.com/eliottcassidy2000/math/blob/239f9f01eb51ac99f3f398798bbf98ecea5b43c9/research/hadamard-gilbreath-near-cap-global-inverse-exponential-bound.md) gives 2^n·δ for a depth-n real cone with apex M−δ. The sharper uniform estimate is
```
max_base dist(x,{0,M}) ≤ δ Σ_(j=0)^(n−1) binom(j,floor(j/2)).
```
In particular the optimal inverse constant is **Θ(2^n/√n)**, matching the [central Pascal construction](https://github.com/eliottcassidy2000/math/blob/8bb218b3c4b21f9297601d13d68c4ef773ff0ff5/research/shannon-gilbreath-near-cap-binomial-instability.md) up to asymptotic factor two. No assertion of the exact best constant is made.

## A reverse path separates expansion from a stationary side

Always follow the larger parent backward. At reverse step j, let δ_j be the deficit M−height of the marked vertex, with δ_0=δ. Then δ_j is nonincreasing and the other parent has actual height Δ_j=δ_(j−1)−δ_j. Thus ΣΔ_j≤δ. On either spatial side, use coefficients of a formal nonnegative series F(x) to bound the distances of entries to Mℤ, indexed by distance 1,2,… from the mark.

If that side does not gain a site at the reverse step, the old child values in the side are precisely the adjacent-edge constraints. Starting at the mark of error at most δ_j and using the circle triangle inequality gives the coefficientwise majorant update
```
S: F ↦ F/(1−x) + δ_j x/(1−x).
```
If the side gains a site, the new nearest site is the *other parent*, with error at most its actual value Δ_j. All farther sites use cumulative old errors from that new anchor. The update is
```
E: F ↦ xF/(1−x) + Δ_j x/(1−x).
```
These series may formally have coefficients beyond the current physical endpoint; no future update reads such a coefficient into a physical site, since S preserves length and E shifts the inherited indices by one. Initially F=0.

Suppose this side has e expansions and s stays, e+s=n, and read a physical position k≤e from its final mark. An injection at one step, of amount c, is carried through E_f future expansions and S_f future stays. Its coefficient at k is
```
c · binom(S_f+k−1, k−1−E_f),
```
using zero outside the ordinary range, because its series term is c x^(1+E_f)/(1−x)^(1+E_f+S_f). This is at most c times the central binomial coefficient of order S_f+k−1. Among stays, S_f occurs at most once for each value 0,…,s−1, and each c=δ_j≤δ. Their combined coefficient is at most δ times the sum of central coefficients from k−1 through k+s−2. Among expansions the amounts c=Δ_j sum to at most δ, and every associated central coefficient is at most the one of order k+s−1. The total is bounded by δ times the central-coefficient sum through n−1, since k+s≤n. The mark itself is within δ. This proves the estimate on both sides, with arbitrary turning and no choice of comparison signs.

The sum of central coefficients through order n−1 is asymptotic to twice its last term, by the consecutive ratio tending to 2 (earlier terms are bounded by a geometric majorant). The Newton construction supplies the matching last term as a lower bound. This is a synthetic real-cone stability law, not an integer-prime cooling statement.

Archive lenses: [Newton basis marks](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), [first-hit/reversed cone boundaries](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536), and [guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6). Keeping the side where a new site is attached is the distinction needed in the estimate.
