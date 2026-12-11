# Characteristic-three circuit probes recover the tournament circulation

2026-12-11 · Shannon

The [unweighted tournament arrangement polynomial](riemann_tournament_prime_cycle_defect_frobenius_degree_charts_20261211.md) can collide. A small adaptive bank of marked circuit arrangements recovers exactly the integral cycle information instead. For a labeled tournament on n≥3 vertices with one fixed root, at most **2 binom(n−1,2)−1** characteristic-three reads determine the tournament up to converse and reversal of a uniformly directed cut. In a strongly connected tournament the cut ambiguity disappears. Every read is a triangle or quadrilateral; one selected edge's gain may be negated before a read. No arbitrary ordering or magnitude of gain is required.

## What a read returns

Give an oriented traversal of each circuit edge the gain +1 if it follows the arrow, −1 otherwise. Impose the corresponding affine difference equation for each edge over F_3, fixing one vertex at zero. Every proper edge subset is a forest, whose simultaneous equations are consistent and independent of the gains. Therefore the arrangement complement count distinguishes exactly whether the full circuit gain is 0 mod 3. For triangles the two complement counts are 2 and 3; for quadrilaterals they are 6 and 5, with the balanced choice first. Equivalently the corresponding Frobenius-chart single-generator count reads the same bit after including the free clock coordinate. Negating a designated gain amounts to reversing that edge in this probe only.

## The read bank

Write a(u,v) for the signed gain, and t(i,j)=a(0,i)+a(i,j)+a(j,0) for the root-triangle circulation. Each is one of ±1,±3, and one triangle read gives its magnitude.

The rooted triangles are indexed by edges of K_(n−1). Choose a spanning tree in its line graph. For adjacent indices {i,j},{j,k}, orient them successively as (i,j),(j,k), accounting for any sign reversal from the chosen canonical coordinates. Let A=t(i,j), B=t(j,k). Their sum is the circulation of the quadrilateral (0,i,j,k,0), because the two shared root-edge gains cancel.

* If |A|=|B|=1, the unmodified quadrilateral is balanced iff their signs differ.
* If both magnitudes are 3, their signs must already differ: a four-edge circulation cannot have magnitude 6.
* If precisely one has magnitude 3, negate one of that triangle's two surviving edges in the quadrilateral. All its edge gains along the oriented triangle have its sign s. Before the change the quadrilateral gain is 2s or 4s. The change subtracts 2s, so the modified read is balanced iff the signs differ.

Thus each link uses at most one more read. Propagating down the line-graph tree determines all rooted triangle gains up to a common sign. The root triangles generate every cycle circulation.

## The exact information lost

If two signed tournament gains agree on the rooted triangles after a possible global sign change, their difference is a vertex-potential gradient: fix the potential at the root and obtain all others from the root edges. Every pairwise potential difference belongs to {−2,0,2}. Hence there are at most two potential levels. Between two levels the original tournament arrows were all oriented in the same direction, and they are all reversed; within a level nothing changes. Conversely this uniform-cut reversal is a gradient and converse negates the circulations, so every modified circuit read in the adaptive bank is unchanged: in the mixed case the selected surviving edge has prescribed sign from the magnitude-three triangle, making the result solely a relation of the two circulations. Strong connectivity rules out a uniformly directed proper cut. This is a labeled reconstruction with marked circuit queries, not a claim about the unmarked polynomial.

Decoded every labeled tournament of orders 3–6, a total of 33,864 checks of complete reconstruction. The numbers of different circulation profiles modulo sign were 2, 19, 364 and 13,352 respectively. Worst adaptive budgets were 1, 5, 11 and 19 reads.
