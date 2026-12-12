# The rank-three Smith spectrum is an interval after fixing its first exponent

Extend [the rank-three holes and pinned-exponent family](https://github.com/eliottcassidy2000/math/commit/9dd16ff12c56fc9ba72452879e33384ff79bf342). There can be holes in the joint dominance region even though both individual prefix projections are intervals. Nevertheless, in rank three with each downward adjacent shear used once and arbitrary unit diagonal losses, **for any fixed first exponent s₁ the set of attainable two-exponent sums s₂ is an integer interval or is empty**. The formulas below give exact membership, not just this convexity statement.

Let a,b,c be the total diagonal losses on lanes 1,2,3. The two shears go 1→2 and 2→3 with respective costs t,u≥0 and unit leading coefficients. All orders of those two shears and the single-lane unit losses are allowed. Write A=min(a,b,c), B=min(a+b,a+c,b+c). Let x=t+X and y=u+Y be the costs of the two one-seam entries. The ranges in either order are 0≤X≤a+b and 0≤Y≤b+c. The entire joint spectrum consists of the following two maps of integer polygons:
```
1→2 before 2→3:
 X+Y≥b
 s₁=min(A,x,y,x+y−b),  s₂=min(B,c+x,a+y).

2→3 before 1→2:
 X+Y≤a+b+c
 s₁=min(A,x,y),        s₂=min(B,c+x,a+y,x+y).
```
Recover the Smith list as (s₁,s₂−s₁,a+b+c−s₂). For a direct membership test at any magnitude, choose one attaining term for each min and ask for the two-by-two interval constraints on x, y and x+y; these have integral vertices, so real feasibility is enough.

## Exact polygons and minors

Write X as the lane-1 loss up to its crossing plus the lane-2 loss after that crossing: X=p+v with 0≤p≤a and 0≤v≤b. Write Y=q+w with 0≤q≤c and 0≤w≤b, where w is the lane-2 loss before the second crossing. In the forward order the single lane-2 timeline requires v+w≥b. Taking v=min(b,X), w=min(b,Y) shows this is possible precisely when X+Y≥b. In the reversed order it requires v+w≤b; taking v=max(0,X−a), w=max(0,Y−c) shows that X+Y≤a+b+c is exact. All legal choices are realized by distributing the unit steps before, between and after the two shears.

The entries off the diagonal have costs x and y, and the corner 1→3 occurs only in the forward order, with cost x+y−b. The extreme two-by-two minor is the product of the two single crossings minus the corner entry times the middle diagonal. In the forward order the two terms are literally equal, including their unit coefficients, so it vanishes in every characteristic. In the reverse order it is a monomial of order x+y. The other two nonprincipal minors have costs c+x and a+y. This gives the displayed joint formulas.

## Connected fibers

For k=s₁=A, the feasible integer points in each polygon are connected by unit coordinate moves. In forward order the constraints are lower bounds on x,y and x+y, so move upward to the top corner. In reverse order x,y have lower bounds and x+y an upper bound, so move downward to the bottom corner. The value of s₂ changes by at most one per move. Both polygons attain B: take (X,Y)=(a+b,b+c) in the forward order and (a,b+c) in reverse. Their images therefore overlap.

For k<A, in reverse order the k-fiber consists of the two possible segments x=k, y≥k and y=k, x≥k. If both exist then they meet at (k,k), by the downward-closed sum bound. Hence its s₂-image is one interval.

In forward order, the portion x=k requires y≥b, and has s₂=min(B,c+k) throughout. This value already occurs in reverse order at x=k and y=max(c,b,u,b+t+u−k). Indeed every term in that maximum satisfies the box bounds and the reversed sum bound (use k<A≤a), while y≥b and y≥c ensure the other terms in s₂ cannot lower it. By symmetry the forward portion y=k is absorbed in the same way.

The only remaining forward portion lies on x+y=k+b with x,y≥k. If it is feasible at all, then k≥t+u; consequently the whole integer segment from (k,b) to (b,k) lies inside the polygon. Along successive points of that segment s₂ changes by at most one. Its endpoints are the two boundary values just absorbed into the reverse interval. The total fiber is therefore an interval. The proof also covers absent segments and zero shear costs.

## Checks

Direct multiplication of the exact integral factors evaluated at h=2 matched the full joint formula for all 1,024 choices of a,b,c,t,u in 0..3, independently enumerating all three-bin placements of each coordinate's losses. The two polygons checked the interval assertion for all 59,049 choices in 0..8. In the original (1,1,2;1,0) example the attainable prefix pairs are (0,1) and (1,2), so the theorem does not restore the missing pair (0,2). The proof does not claim that a comparable section theorem holds in all ranks or for repeated shears.
