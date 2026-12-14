# Erdős #151: six disjoint free edges at order 40 and degree nine

Let G have maximum degree d≥8 and n≥floor(d²/2). Assume the free edges (edges in no triangle) form a matching. Then:

1. With at most **d−3** free edges, some degree-d open neighborhood extends to a safe (d+1)-set.
2. With at most **d−2** free edges and d even, a safe (d+1)-set still exists; its construction at equality need not use a degree-d neighborhood.
3. With at most **d−2** free edges and d odd, a degree-d neighborhood extends if no free edge meets any degree-d vertex.

Here safe means avoiding all ambient-maximal cliques of size at least two. This improves the [d−4 disjoint allowance](https://github.com/eliottcassidy2000/math/commit/ad071031d947f1db4f9d9c0dc56e205ab3c62693), using the Atlas distinction between [joint book budgets and switching centers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-page-budgets-to-clique-transversals.md). At n=40,d=9 the first conclusion allows six disjoint free edges, the third seven under its placement restriction. [Unrestricted Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) remains open.

## No free edge meets a degree-d vertex

Assume no degree-d neighborhood S=N(v) extends. Write U=V−(S∪{v}), F=G[S], b=the number of exceptional exterior vertices having a free edge into S, Δ=Σ_(a∈S)(d−deg(a)), D=the number of deficient sites in S, and E=Σ_(ordinary w)(|N(w)∩S|−2)+Σ_(exceptional w)|N(w)∩S|. Let ε=d mod 2, c=2+ε and X=2e(F)−d. No site of F is isolated. Every ordinary outside vertex sees a link edge (otherwise it extends safely), and **clean** means ordinary with exactly two S-neighbors. As in [the clean-shadow proof](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc),
```
Δ+E+X ≤ c+2b,  X≥ε,  E≥b.
```
Here each marked free endpoint in S is deficient and the marked sites are distinct, so Δ≥b. The same inequality at any other degree-d center gives X≤c there. Thus each degree-d site of S sends at most c clean incidences by the clean-shadow argument. Each deficient site has at most d−3 exterior neighbors. Crucially, **one slot at each marked site is already spent on its exceptional free neighbor**, not on a clean neighbor. Therefore with A=d−3−c≥3,
```
2|U| ≤ dc + A D + 2E − b ≤ dc + 2A + (A+1)b.
```
The last inequality uses Δ+E≤2+2b, E≥b and D≤Δ. At b≤d−3 this is strictly smaller than 2|U|≥d²−2d−2−ε.

For b≤d−2 equality or near equality is the only issue: the upper bound at b=d−2 is d²−2d−2 for either parity. In that case set e=E−b, x=X−ε and δ=b+2−e−x−Δ. These are nonnegative, and the bound loses at least (A−2)e+A(x+δ+Δ−D) relative to its maximum. If d is even, equality forces E=b, X=0 and D=Δ=d. The link is a perfect matching, all sites have ambient degree d−1, each ordinary exterior vertex sees exactly a matching edge, and each exceptional exterior vertex sees only its marked endpoint. Marked and unmarked sites cannot be paired together (their exterior counts would differ). The two unmarked sites therefore form an edge of true twins a,z of degree d−1.

Then N(a) is a safe star link centered at z. From outside N[a], discard the at most f≤d−2 vertices with a free edge into N(a). All remaining vertices are nonadjacent to z because a,z are twins, and there are at least n−d−f>d+1 remaining for d≥8. Choose two nonadjacent ones. Neither can complete an ambient-maximal clique with the star link, and no clique contains both, giving a safe (d+1)-set.

If d is odd, the slack is at most one. Hence x=δ=Δ−D=0, e≤1, and each deficient site has deficiency one. Now X=1 implies F is a P₃ plus isolated matching edges. At every ordinary outside vertex designate its witness link edge; the remaining incidences, plus all exceptional incidences beyond the unique mark, number e≤1. On the P₃ the two leaf cross-degrees total at least 2(d−4), while the center cross-degree is at most d−3. Designated edges contribute equally to leaf total and center, so their difference could be at most e, impossible for d≥9. This proves the third assertion.

## A degree-d vertex meets a free edge

Choose such a center v. Its unique free neighbor x is the only isolated site in F, and every other free edge misses x. Let S'=S−{x}, F'=G[S']; let b count exceptional exterior vertices, all of which mark different sites in S'. Every ordinary exterior vertex sees an edge in F'. Define Δ'=Σ_(a∈S')(d−deg(a)), X'=2e(F')−(d−1), and E' to count non-designated incidences in S' after assigning one witness edge to every ordinary w and its marked site to every exceptional w. Counting cross-incidences at S' gives
```
Δ'+X'+E' ≤ b−d+4+ε,  X'≥1−ε,  b≤f−1.
```

If d is even and f≤d−3 this is impossible. If d is even and f≤d−2 it forces b=d−3, X'=1, Δ'=E'=0. Thus F' is a P₃ plus matching edges. The two leaves have at least 2(d−3) cross-incidences after subtracting their possible marks, while the center has at most d−3. These cross-incidences, after marks, are all designated edges and must balance. Contradiction.

If d is odd and f≤d−3, necessarily b is d−5 or d−4, X'=0 (it is even), and Δ'+E'≤b−d+5≤1. Thus F' is a matching. For a pair yz, let m_a be the free mark, δ_a the deficiency, and η_a the non-designated cross-incidence count at a. Both ends have the same number of designated ordinary visitors. Since both have one neighbor in F' and see v, the quantity m_a+δ_a+η_a agrees on y,z. For b=d−5 no deficiency or extra is available; there are four unmarked sites forming two unmarked pairs. For b=d−4 there are three unmarked sites; the odd number of marks forces one mixed pair, and the unique possible extra or deficiency is spent on the unmarked endpoint of that pair. Thus in both cases there is an unmarked pair a,z with no deficiency or extra, hence true twins of degree d.

The degree-d center a itself meets no free edge. Its link contains z, v and their designated ordinary visitors, so at most one already counted free edge can cross that link (vx). The unaccounted budget is at most f−1−b≤1. Therefore b_a≤2 and X_a≤c+b_a≤5 by the basic link budget. But z is universal in that link, forcing X_a≥d−2≥7. Contradiction.

## Arithmetic audit

The following integer check exercises the two scalar boundaries, not graph enumeration.
```js
for(let d=8;d<=1000;d++){
 const eps=d%2,c=2+eps,A=d-3-c,L=d*d-2*d-2-eps;
 const upper=b=>d*c+2*A+(A+1)*b;
 if(!(upper(d-3)<L&&upper(d-2)===L+eps&&A>=3))throw Error(d);
 const budget=b=>b-d+4+eps;
 if(eps===0&&!(budget(d-4)<1&&budget(d-3)===1))throw Error(d);
 if(eps===1&&!(budget(d-5)===0&&budget(d-4)===1))throw Error(d);
}
```

## Local form without a global free-edge budget

When no free edge meets any degree-d vertex, the entire first argument works with **no global cap on the size of the free matching**: require only b_v≤d−2 at every maximum-degree center. The all-neighborhood bound X≤c uses the matching and the absence of full-degree free endpoints, not the total number of edges. In the even equality case at a deficient twin, at most |N(a)|=d−1 outside vertices can have a free edge into N(a), again by the global matching condition, so there are still at least n−2d+1>d+1 candidates for the nonadjacent pair. This gives a safe (d+1)-set for either parity, and a degree-d neighborhood extension for odd d. Compare the [local collision budget](https://github.com/eliottcassidy2000/each-problem/blob/67f74f94a30491d9c6a922cd3a169d5c66a1cbef/erdos-151/local-free-endpoint-collision-budget.md); the extra gain here is the debit of the already-used exceptional slot at each distinct marked site.

Related stronger global odd-degree case: [the independent marked-center proof](https://github.com/eliottcassidy2000/math/commit/fee6af46956ff887bb17620b0fce2b4120d6c55f) allows a matching of d−2 free edges for odd d≥9 even if it meets a degree-d center. The local no-global-cap statement above is separate.
