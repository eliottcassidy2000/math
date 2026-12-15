# Kurz's polycube deficit is controlled by Ferrers variance

Let a=(a_1,…,a_d) be the direction counts of a spanning tree of the cell-adjacency graph of an n-cell polycube. Thus Σa_i=n−1. [Kurz, Proposition C](https://arxiv.org/html/2612.18485v1) bounds its convex hull volume by F(a)=Σ e_j(a)/j!, with equality attainable for each prescribed profile by choosing coordinate arms anchored at one cell. This note derives a sharp runner-up *direction-profile* bound and a uniform stability inequality.

## An exact transfer price

Hold all but two variables fixed, and put G(v)=Σ e_j(v)/(j+2)! for the remaining list v. The two-variable part of F is a constant plus a coefficient times x+y plus G(v)xy. Consequently balancing x≥y+2 by one unit increases F by exactly
```
(x−y−1) G(v).
```
Since G(v)≥1/2, and the same move decreases x²+y² by 2(x−y−1), if a* is the balanced integer profile of sum n−1 then
```
F(a*)−F(a) ≥ (Σ a_i²−Σ (a_i*)²)/4
           = 3·[Σ a_i(a_i+2)/12 − Σ a_i*(a_i*+2)/12].
```
The terms in the bracket are the summed variances of named uniform Ferrers ramps on 0,…,a_i, the [inverse cycle traces](https://github.com/eliottcassidy2000/math/blob/75e47903dfa65b38c2d8d70806746628751b9377/research/sixty-minus-one-twelfth-divisor-cycle-icosahedral-dictionary.md) for cycles of length a_i+1. For d=2 the inequality is always an equality. If the graph's actual hull fails to reach F(a), its loss from the optimum can only be greater. This reuses the same **variance**, not just the number 12.

## Sharp runner-up for unbalanced profiles

Write n−1=ds+r with 0≤r<d. In the balanced profile there are r high entries s+1 and d−r low entries s. For d≥3 and n−1≥2 the highest F among unbalanced profiles is obtained as follows:
- If r≥2, replace two high entries by s and s+2.
- If r≤1, replace two low entries by s−1 and s+1, provided s≥1.

The only cases with d≥3 omitted by these conditions have no unbalanced profile (sum zero or one). For d=2 with r=1, the only possible inverse step is from the mixed pair (s,s+1) to (s−1,s+2); it exists when s≥1. The exact loss is G(v) for the equal-pair choices and 2G(v) for the mixed pair.

Proof: every unbalanced profile strictly improves along balancing steps until one before the optimum, so the best unbalanced profile is one of the inverse moves just listed, or a mixed inverse move with s≥1. If two highs exist, removing two highs gives the smallest remaining list, hence the smallest positive G, and the mixed penalty has an extra factor two. If only one high exists, compare the mixed penalty 2G(v,s) with the low-pair penalty G(v,s+1). Write G(v,x)=A+Bx with positive A,B. Their difference is A+(s−1)B>0. If there is no high entry the low-pair case is the only one. The arm construction achieves the bounds.

## Level five, three axes

A 5-cell polycube has four spanning-tree edges. In three axes the balanced profile (2,1,1) is literally the exponent profile of p²qr. Its maximum hull volume is 47/6. The best unbalanced profile is (2,2,0); it has hull volume 7. The exact gap is 5/6, equal to G(2)=1/2+2/6, not a heuristic quadratic penalty. The stability bound from ramp variance alone gives 1/2. The gap is a claim about **direction counts**, not an assertion about the second-largest hull volume over all 5-cell polycubes: a shape with balanced counts may still lose volume for another reason.
