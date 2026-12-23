# Exact off-center target distance on a projective star bank

2026-12-23. Circular pass 24/223, second session on [note 205](https://github.com/anthropics/crypto-notes/tree/main/notes/000205-three-query-lcc-bound). Reread correctors.tex's smooth-versus-fixed observation setup. The previous projective-ray result placed the target at the center; here moving it off-center changes the optimal zero-set geometry. This is a finite polynomial observation bank theorem only.

Let s distinct lines through a point O of PG(2,q) supply all their projective points as reads, excluding a target X on one line and distinct from O. Assume 2<=s<=q+1 and 1<=d<q. Among homogeneous degree-d polynomials f with f(X)≠0, the exact minimum number of nonzero read positions is
Δ=(s-k)(q-d+k)−1, k=min(d,s−1).
Thus for s>d it is (s−d)q−1; for s<=d+1 it is q−d+s−2. As usual, specified sets of E wrong reads and F announced erasures can universally distinguish the target value iff 2E+F<Δ.

Proof. Write k' for the number of sampled lines on which f vanishes identically; since f has degree d<q this is exactly the number of their linear defining forms dividing f. The target line is not a factor. Thus k'<=k.

If k'>0, remove those k' factors. On any of the remaining s−k' lines, at noncenter points the removed factors do not vanish. The residual polynomial has degree d−k' and does not vanish identically on that line, hence has at most d−k' zeros. This gives weight on the bank >=(s−k')(q−d+k')−1 (the center vanishes and the excluded target is nonzero). As a function of k' the bound is concave, minimized over the integer interval [1,k] at an endpoint. For k=d the difference of the endpoint k'=1 and k'=d equals (d−1)(q−s+1)>=0. For k=s−1<=d the difference is (s−2)(q−d)>=0. Hence the stated endpoint k is always best among positive k'.

If k'=0 and the center vanishes, every sampled line has at most d−1 noncenter zeros, yielding >=s(q−d+1)−1. This is no smaller than the stated answer (in fact k=1 already improves it). If the center is nonzero, each line has at most d noncenter zeros, yielding >=s(q−d) after canceling the contributions of the included center and omitted target. For s<=q and k=d the difference from the desired bound is d(q−s)+1>0. For k=s−1<=d the difference is s(q−d)−(q−d+s−2)=(s−1)(q−d−1)+1>0. The remaining s=q+1 case is the whole projective plane. Any degree-d nonzero homogeneous polynomial has at most dq+1 rational zeros: if it has a rational line factor, remove it and use the affine degree-(d−1) zero bound away from that line; otherwise take any zero point and count at most d−1 other zeros on each of the q+1 lines through it. For d<q this gives <=dq+1 in either case. Thus target-separated weight is >=q(q−d+1)−1, the claimed formula for s=q+1.

Attainment: choose k star-line factors excluding the target line. When k=d this gives exactly q noncenter nonzero points on each other line, minus the target. When k=s−1<d only the target line remains. Choose d−k additional linear factors meeting it at distinct noncenter points not equal to X, possible because d<q. The nonzero count is then exactly the formula.

Direct enumeration of all homogeneous forms of degrees one and two (degree less than q) over q=2,3,5, for every s=2,...,q+1, checked 64,520 target-nonzero forms in 18 cases with no deviation.

## Center versus off-center
When X=O, a polynomial separating the target cannot contain any star-line factor; the earlier central bank has distance s(q−d) for s<=q, and full-plane distance q(q−d+1)−1 for s=q+1. Off-center, killing entire other rays is permitted. In particular when s<=d+1 the number of extra rays beyond the target line buys only one additional unit of target distance per ray. Full-plane symmetry washes the distinction away. This is a geometric fault budget for the marked target, not a statement of globally locally correctable code parameters.

Three archive links:
- [Projective one-erasure sharp remainder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md): retain exact target direction.
- [Gilbreath moving wall pulse staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-moving-wall-pulse-staircase.md): moving a single mark can change all admissible vanishing patterns.
- [June wedge clearance cascade](https://github.com/eliottcassidy2000/math/commit/85654b894b7e935d23044afcf0c1a0a74fa40dd1): the extremal boundary is determined by the surviving ray geometry rather than the raw sample area.
