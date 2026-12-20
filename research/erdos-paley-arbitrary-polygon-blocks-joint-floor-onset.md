# Arbitrary lists of locked polygon blocks: exact minimax onset

The [two-polygon calculation](https://github.com/eliottcassidy2000/math/blob/6e872147a1d58d5f7e64237c360d11abface39a8/research/paley-even-odd-polygon-phase-floor-and-onset.md) extends to any finite list of independent regular polygon clocks. The largest even polygon and largest odd polygon determine the floor. Their **multiplicities** determine the exponent and the new leading coefficient when both are active.

For each block project all its rotated vertices onto one axis. Let H be half the range of the union of projections. For the largest even and odd orders respectively, put α=π/(even order), β=π/(odd order), and let r,l be their multiplicities. A singleton counts as an odd block of order one. All clocks are uniform and independent. Write p=sin α. Below, the leading coefficient is before multiplying by the probabilities for inactive blocks.

| Regime | Limiting interval up to reflection | Active blocks | Lead of Pr(H≤floor+ε) |
|---|---|---|---|
| α>β | [−cos β,1] | l largest odds | 2[2/(β sin β)]^l ε^l |
| α<β/2 | [−cos α,cos α] | r largest evens | [1/(α p)]^r ε^r |
| α=β/2 | [−cos α,cos α] | both | [1+l/(r+1)] ε^(r+l)/(α p)^(r+l) |
| β/2<α<β | [−cos α,cos(β−α)] | both | 2^(r+l+1) ε^(r+l) / [choose(r+l,l) α^r β^l p^(r+l) λ^l (1−λ)^(r+1)] |

In the last line λ=sin(β−α)/p. The floor is the half-length of the displayed interval. The equality α=β cannot occur for integer even and odd orders. With only evens use the second formula, and with only odds of largest order at least three use the first. The degenerate all-singleton list, whose floor is zero, is not covered by the first formula.

Each inactive block independently multiplies the coefficient by its probability of fitting into the limiting interval [−L,U]. An even block of half-gap α' contributes (1-\arccos(\min(L,U))/α'); an odd block of gap β' contributes (1-(\arccos L+\arccos U)/β'). Only nonnegative parts are used. In the stated regimes these are positive for all inactive blocks. This recovers the independent singleton/sign-pair multipliers in the [two-block calculation](https://github.com/eliottcassidy2000/math/blob/6e872147a1d58d5f7e64237c360d11abface39a8/research/paley-even-odd-polygon-phase-floor-and-onset.md). All statements are conditional on the abstract phase model, not realization in split Paley fibers.

## Reduction and the one-active-class cases

Fold an even angle to uniform θ in [0,α], with interval [−cos θ,cos θ]. Fold an odd angle to uniform θ in [0,β], with interval [−cos(β−θ),cos θ]. Containment of a target interval imposes one angle restriction in the even case and two inverse-cosine endpoints in the odd case, yielding the inactive factors above. In particular any interval that can accommodate the largest block of a parity can accommodate all smaller ones of that parity. Hence the floor is the known two-block floor.

If only odds are active, for small excess they must all lie near the same endpoint of [0,β]. Then their maximal displacement from it is at most (2ε/\sin β+O(ε²)), giving the first line and its two orientations. If only evens are active, each angle must be within (ε/p+O(ε²)) of α. These give the first two formulas. Since the limiting interval is fixed up to reflection and no inactive boundary has positive mass, the independent fitting probabilities multiply the leading terms.

## Equality cone: β=2α

Use scaled even excesses (p(α-θ_i)/ε) and odd displacements (z_j=p(θ_j-α)/ε). Let E be the maximum of the r even excesses. The leading half-range constraint is
```
max(E,−min z) + max(E,max z) ≤ 2.
```
For E∈[0,1] this means all z's lie in [−(2−E),2−E] and their spread is at most 2. Its l-dimensional volume is (2^l[1+l(1-E)]): integrate the minimum z, with the other l−1 coordinates in the next length-two interval clipped at the right boundary. Integrating against (r E^{r-1}dE) gives (2^l[1+l/(r+1)]). Multiply by the folded densities (1/(αp)^r(βp)^l) and simplify using β=2α. This yields the third formula. With r=l=1 it equals (3/(2α²p²)), as in the pair result.

## Asymmetric cone: β/2<α<β

Write γ=β−α. For one orientation, all active odds must be at θ near γ. With (z_j=p(θ_j-γ)/ε) and E as above, the constraint is
```
max(E,max z) − λ min z ≤ 2.
```
For fixed E, the minimum u can range from (E−2)/λ to 2/(1−λ); all other z are between u and 2+λu. The conditional volume is consequently
```
(1−λ)^(-1) * ((2−(1−λ)E)/λ)^l,   0≤E≤2/(1−λ).
```
Integrate against (rE^{r-1}dE). The resulting beta integral contributes the reciprocal binomial coefficient (1/\binom{r+l}{l}). Multiply by the same folded densities as at equality and by two for reflection, giving the fourth line. All displayed cones are bounded in their active coordinates, because each corresponding one-sided slope is nonzero in its stated regime. Taylor approximation and the zero-volume cone boundaries therefore justify the leading terms.

This extends the [near-floor locked-pair law](https://github.com/eliottcassidy2000/math/blob/2171ee459065c294aea01eb220f7fc99e2f1aa0d/research/erdos-paley-locked-pair-sign-anchors-near-floor-tail.md): the new reciprocal binomial factor records the competition of the two independent blocks of extremal coordinates rather than multiplying their individual onset probabilities.
