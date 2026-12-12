# Exact worst apex surcharge at every order

Let the move system be the [marked-apex tournament chart](https://github.com/eliottcassidy2000/math/commit/df66816f98bf8535a0fa6d8d726d26f416b1fdf3), and let H count the arcs on which start and target differ. Euler's [bound and extremizers](https://github.com/eliottcassidy2000/abstract-structures/commit/3e843bb0e6941d27f6fcf275d1258101a5a64ff4) give distance−H≤2 floor((4m−2)/9) on 2m vertices. The exact maximum for every m≥1 is
$$
2\left(\left\lfloor(4m-2)/9\right\rfloor-\mathbf 1_{m\equiv3\pmod9,\ m\ge12}\right).
$$
In particular the exception is a parity-of-the-triangle-packing obstruction, not a failure of the degree count at real masses.

## Reduction to blocked triangles

By the exact distance law and König's theorem, half the surcharge equals the largest independent set of locked components in the legal high-to-low buffer graph. Every locked component of the disagreement digraph is Eulerian and nontrivial, so it contains a directed cycle. The tournament induced on it then has a directed triangle (a shortest cycle in a tournament is a triangle). Select one per component. Thus the largest possible half-surcharge is exactly the maximum number a+b of vertex-disjoint triangles, with a in the high shore and b in the low shore, among all near-regular boards, such that **all** arcs between the selected shores go from low to high. Conversely reverse just the chosen triangles to realize exactly that surcharge.

Write h=3a and l=3b. Necessarily h,l≤m, and when both are positive the score budget gives h+2l≤2m−1 and 2h+l≤2m−1, as in Euler's proof. We show these necessary conditions are sufficient.

## Completing the orientation

On the specified triangles prescribe a directed cycle in each, and prescribe all l·h cross arcs. The remaining edges are assigned to their tail endpoints with prescribed remaining outdegree capacities. The elementary bipartite allocation condition (Hall with capacities, or integral max flow) is equivalent to testing, for every vertex subset S,
$$
\binom{|S|}{2}+\#\{\text{prescribed arcs from S to its complement}\}
\ \le\ \sum_{v\in S}\text{target outdegree}(v).
$$
Indeed subtract prescribed internal edges and prescribed outgoing arcs from the respective free-edge and remaining-capacity counts; total capacity equals the number of free edges.

Let x,y,z,w count vertices in S from respectively the selected highs, selected lows, remaining highs and remaining lows. The maximum possible prescribed arcs out of S are y(h−x)+f_a(x)+f_b(y), where f_c(t)=min(c,t,3c−t); each partially included triangle contributes exactly one, and this number of partial triangles can be realized. Thus the slack is
$$
m(x+z)+(m-1)(y+w)-\binom{x+y+z+w}{2}-y(h-x)-f_a(x)-f_b(y).
$$
For fixed y,z,w, the slack before subtracting f_a exceeds its linear interpolation between x=0,h by x(h−x)/2, which is at least f_a(x) whenever 0<x<h, since h≥3. The corresponding argument for y gives a minimum at x∈{0,h}, y∈{0,l}. The slack also attains a minimum at the endpoints for z and w by concavity. Degenerate zero groups have only one endpoint. This proves that directed triangles impose no extra score-completion constraints compared with the coarser four-block, all-backward boundary.

When y=0 or x=h there is no remaining prescribed outward term at those corners; their inequalities already hold for the near-regular score sequence since it is realizable without constraints. When x=0,y=l, the four tests in (z,w), after subtracting hl, become:
- z=w=0: 2h+l≤2m−1 when l>0;
- z=0,w=m−l: hl≤m(m−1)/2;
- z=m−h,w=0: h(h+1)+l(l+1)≤m(m+1);
- z=m−h,w=m−l: h+2l≤2m−1 when h>0.

Assume both shores are positive (a zero shore makes all outward prescribed terms zero at the corners). The two linear inequalities imply hl≤((2m−1)/3)²≤m(m−1)/2 for m≥2. The convex quadratic in the third test is maximized on the polygon defined by these two linear constraints and nonnegativity at a vertex. At the two nonzero axis vertices its value is m²−1/4; at the symmetric vertex it is 2(2m−1)(2m+2)/9. Both are below m(m+1). This finishes score completion for every admissible h,l.

## Evaluating the integer maximum

One shore can contribute floor(m/3). With both shores used and s=a+b, the most permissive split is as balanced as possible; the two linear inequalities become 3(s+ceil(s/2))≤2m−1 for that split, which also gives h,l≤m. For s even this is 9s≤4m−2, and for s odd it is 9s≤4m−5. Put m=9q+r for r=0,…,8. The candidate floor((4m−2)/9) exceeds the permitted balanced-split maximum only at r=3, where it is odd and exceeds that maximum by one. At m=3 the one-shore solution restores that one; for m≥12 one shore is no better than the balanced maximum. The cases s<2 are provided by the one-shore option. The theorem follows.

A direct integral assignment calculation through m=45 matched this formula, independently of the derivation. The orientation completion and block-counting argument are the all-order proof. No Hamilton-path count range is claimed.
