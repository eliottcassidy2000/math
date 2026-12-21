# The cheapest invisible center: factorial capacity and optimal affine-group size

Using [Cauchy's many-height determinant theorem](cauchy-many-height-determinant-seams-exact-center-map.md), fix odd p, r≥1, and Q=(E[p])^r⋊Aut(E) with E=⊕ C_(p^a_i)^(m_i), a₁>…>a_h>0, a_(h+1)=0. Let M_j=Σ_(i≤j)m_i, g_j=a_j−a_(j+1), and a=a₁. The center has order p^(a−1); its image in Q_ab has order p^d with
d=max(0,max_j(g_j−1−v_p(M_j))).
We optimize the actual group, subject to a specified top height a and desired d≤D, where D≥0 is integral. D=0 means an entirely derived center.

## 1. Exact capacity with fixed rank or fixed number of heights

A cut at cumulative rank x can carry any positive gap up to
`c(x)=D+1+v_p(x)`.
Distinct cut labels are strictly increasing and the last is the total rank m. Therefore the largest top height allowed by rank m is
```
C(m)=Σ_(x=1)^m c(x)=(D+1)m+v_p(m!).
```
Equality is achieved with every multiplicity one, gaps c(1),…,c(m); no larger value can occur because every unused cut would have positive capacity. Every height 1≤a≤C(m) is achievable with exactly rank m: for a≥m shorten the individual positive gaps of the full staircase; for a<m use h=a distinct cuts ending at m, each gap 1. This also proves the minimum rank is the unique threshold m*=min{m:C(m)≥a}.

If exactly h distinct heights and total rank m are required (1≤h≤m), the maximum is
```
C(m,h)=(D+1)h+v_p(m)+Σ_(k≥1) min(h−1, floor((m−1)/p^k)).
```
Proof: aside from m itself, select the h−1 most divisible cut labels in 1,…,m−1. The selected valuations sum to the displayed tail-count sum. Every height from h to C(m,h) is attained by shortening gaps on such a maximizing set. Thus the smallest possible surviving exponent for given (a,h,m), a≥h, is max(0,ceil((a−V)/h)−1), where V=v_p(m)+Σ min(h−1,floor((m−1)/p^k)). This is exact, not an average valuation heuristic.

## 2. The same greedy staircase minimizes the *actual order* of Q

Let m*=min{m:C(m)≥a}, and define the canonical gaps by
```
g_x=c(x) for 1≤x<m*;
g_(m*)=a−C(m*−1),  in [1,c(m*)].
```
Take a distinct height block at every x=1,…,m*, each with multiplicity one. This is the unique minimum-order Q among all configurations with top height a and image height at most D (p,r fixed), up to the stated isomorphism of its E.

First the counts give
```
log_p |E|=Σ M_j g_j,
log_p |End(E)|=Σ M_j² g_j,
|Q|=p^(r m+Σ M_j² g_j) ∏_(i=1)^h ∏_(t=1)^(m_i)(1−p^(−t)).
```
The first two are layer counts: at every integral height the number of surviving coordinates is M_j, so the number of ordered coordinate pairs is M_j². Equivalently Hom(C_(p^u),C_(p^v)) has order p^min(u,v). For the third, the fraction of invertible endomorphisms is the product of GL_(m_i)(F_p) fractions, because reducing on E/pE gives a block triangular matrix with independently arbitrary diagonal matrices, and invertibility is exactly invertibility of these blocks. The translation bank contributes p^(rm).

For any feasible shape, consider its a gap units as a multiset of cut labels, using label x at most c(x) times. The sum of their positive weights x, or x², is minimized uniquely by filling the available cheapest labels in order. That gives exactly the canonical gaps above. In particular it minimizes both |E| and |End(E)|. Every competing shape has rank m≥m*. If m=m*, its endomorphism exponent is no smaller, and its invertible fraction is at least (1−1/p)^m*, attained by all multiplicities one. If m>m*, its largest label m must occur, while the canonical largest label is m*. Sorting the two a-unit lists, every competing label is at least the corresponding canonical label. Hence its endomorphism exponent exceeds the canonical one by at least m²−m*². Its invertible fraction is at least (1−1/p)^m. Therefore its order ratio is at least
```
p^(r(m−m*)+m²−m*²) (1−1/p)^(m−m*) > 1.
```
This proves exact global minimality of the group order, not just minimal rank or an asymptotic upper bound. Equality in the same-rank case forces the canonical gap list, so the minimizing E is unique.

Example p=5, D=0, a=7: c(1),…,c(6)=1,1,1,1,2,1. The cheapest six ranks have gaps 1,1,1,1,2,1, hence heights 7,6,5,4,3,1; the center has order 5^6 but all of its determinant reads vanish. Unlike keeping fixed heights (7,4,2) and multiplying copies, the shape itself pays the lost digits.

## 3. A cubic law from relational second moments

Write κ=D+1+1/(p−1). Legendre's factorial identity gives C(m)=κm−s_p(m)/(p−1), so m*=a/κ+O(log a), for fixed p,D. Weighted valuation sums give
```
Σ_(x≤m) x² v_p(x)=Σ_(k≥1) p^(2k) Σ_(j≤floor(m/p^k))j²
                 =m³/(3(p−1))+O_p(m² log m).
```
The last gap may be partial, costing O(m² log m). Thus for the minimum-order group
```
log_p |Q_min| = a³/(3κ²)+O_(p,D,r)(a² log a).
```
In particular, to hide a center of height a−1 completely, the leading coefficient is (p−1)²/(3p²). The exact optimum is an infinite Ferrers staircase with each gap marked by its p-adic valuation. This is a design theorem for the affine piece; it does not claim that a given tower realizes the optimum at a specified rung or that a derived center is already trivial.

## Archive transfers
- [The two opposite tournament tilings](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md) retain ordered coordinate pairs; the sum of squared cut widths above is literally their layerwise relational second moment.
- [The Ferrers e=2 carry timer](shannon-perfect-rotation-e2-first-complete-rung-exact.md) prices a delay per occupied binary level. Here the exact carry budget is v_p(m!) rather than the maximum binary carry: all available cuts are used by the optimum.
- [The arithmetic operation tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) separates additive count, multiplicative cross term and scale. Here ΣM_j g_j and ΣM_j² g_j are distinct information measures, while c(M_j) carries the digit that would be lost by determinant reduction. The [split-center tensor test](https://github.com/eliottcassidy2000/abstract-structures/blob/4f271c40dda02cfafeede707d10ab402170a3fc1/abstract-concepts/split-center-ordinary-aut-two-shore-heisenberg-seam.md) explains why making all determinant reads vanish is useful but does not by itself settle the next ordinary rung.
