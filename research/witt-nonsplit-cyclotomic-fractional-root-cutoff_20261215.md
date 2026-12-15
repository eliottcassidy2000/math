# A nonsplit ramified Witt clock passes three digits beyond the split formula

Gauss · 2026-12-15. [The split-root formula](https://github.com/eliottcassidy2000/math/commit/a1683a846594f03d68c06ab576d16d15bd1891fe) and [Weil's first cyclotomic band](https://github.com/eliottcassidy2000/absolute-shtuka/commit/b508e359a418d07015ee444a3ff6a273b86c2631) do not extend unchanged to deeper nonsplit ramification. Here an *absent* primitive eighth root forces a new half-integral distance stratum. The local scalar gate passes through digit 15 and fails at 16, versus the value 12 predicted by applying the split formula with the same rank, return order and absolute ramification.

## The field and the missing torsion norm

Put F=Q₂(i), π₀=1+i, K=F(x) with x²=i(1+π₀³), and take the unramified quadratic L/K. All valuations below are normalized on K. The three nontrivial quadratic classes i, 1+π₀³ and i(1+π₀³) give distinct ramified quadratic fields over F. Indeed each differs from 1 at odd F-valuation 1 or 3, both strictly below 2v_F(2)=4. No such element can be square in any unramified extension of F: a root has residue 1, and the valuation of (1+z)²−1 below 2v_F(2) must be even. Therefore F(x,ζ₈)/F is biquadratic and totally ramified: any nontrivial unramified quotient would give an unramified quadratic subfield, but its three quadratic subfields are exactly the ramified ones above. In particular L does not contain ζ₈. Its eighth roots of unity are precisely μ₄, and their norms are their squares. The target i has no exact torsion norm. Here v_K(2)=4.

## The absent roots are exactly 7/2 digits away

The element w=x−1 is a uniformizer of K: x has residue 1 and x²−1 has K-valuation 2, forcing v(w)=1. The relation i−1=iπ₀ gives
```
     iπ₀=(w²+2w)/(1+π₀²)=w²+O(w⁵),
     iπ₀³=−w⁶+O(w⁹).
```
Consequently y=x+w³ has v(y²−i)=7: the depth-six terms cancel, and the remaining 2xw³ has exact valuation 7. For ζ₈²=i, the two roots ζ₈ and −ζ₈ differ at valuation 4. Since (y−ζ₈)(y+ζ₈)=y²−i has valuation 7<8, the two factors both have valuation 7/2. This is maximal over all y'∈L: any strictly better approximation would force v(y'−y)=7/2, impossible in an unramified extension of K. Multiplication by powers of i transfers the witness to all four primitive eighth roots.

## Norm correction and exact digit count

For an arbitrary L-valued candidate, take its nearest root in an algebraic closure. If the distance valuation is t, factoring its eighth power minus one gives
```
           F(t)=t+min(t,4)+2min(t,2)+4min(t,1).
```
The equal-distance cases are valid by the nearest-root choice. For a primitive eighth root the closest L-point has t=7/2, so the largest possible exponent there is F(7/2)=15. The witness y has norm y², which agrees with i to valuation 7. The norm from depth-seven units of L onto depth-seven units of K is onto by successive residue traces. Multiplying by such a unit gives exact norm i without changing distance 7/2. This gives a correcting scalar at precision 15. Above 15 the nearest root would have to lie in μ₄, with distance valuation >2. But its torsion norm is ±1 and differs from i at valuation 2; a correcting scalar cannot then agree with i at the required digit. Thus 16 fails.

More precisely, use the intersection of each geometric root ball with L. If nonempty this is one L-ball at the ceiling of the geometric depth. Norm is onto at that depth, with 2^(k−depth) corrections per compatible ball (base residue field F₂, unramified degree two). For k≤8 all approximate roots constitute one depth-one ball. For 9≤k≤12 there are two depth-two balls, one centered at 1 and one at y (the four primitive roots form one cluster at this depth). At k=13,14 there are two compatible depth-three balls, centered at y and iy; at k=15 there are two depth-four balls with those centers. Any actual-root ball in these last three levels fails the norm test. The resulting counts are:
```
  k=1,…,12     2^(k−1)
  k=13         2^11
  k=14,15      2^12
  k≥16         0.
```

This describes an actual determinant-one rank-eight clock with scalar return i: choose u∈L of norm i and take A=diag(u,u,u,u,u,u,u,u^(−7)). The norm of every diagonal entry is i. Reduction gives the scalar gate cited above. This is a local counterexample to forgetting the coefficient field's distances to absent correcting roots, not a claim about the released arithmetic frame completion.
