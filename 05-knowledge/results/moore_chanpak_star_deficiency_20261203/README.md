# The last Pythagorean candidate and marked star-deficiency tests

**Status:** New elementary near-equality and host obstructions for the marked tournament formulation. Neither Chan–Pak nor the degree-57 question is resolved.

## Separate the two statements

The positive consecutive-hypotenuse series is

    (t,(t²−1)/2,(t²+1)/2),  t odd and t≥3.

Its first six triples are (3,4,5), (5,12,13), (7,24,25), (9,40,41), (11,60,61), (13,84,85). The seventh is (15,112,113). In the Moore correspondence t²=4d−3, so the latter two entries are 2d−2 and 2d−1. This identification comes from the spectrum, not from ordinary tournament counts. If the quadratic roots on 1-perp are irrational, Galois-conjugate multiplicities are equal and trace gives d−d²/2=0, hence d=2. Otherwise the difference of their multiplicities is d(d−2)/t. Substituting d=(t²+3)/4 shows that t divides 15. Thus only t=3,5,15 survive among nondegenerate triples; the cases 3 and 5 give Petersen and Hoffman–Singleton. At t=15 the multiplicities are 1729 and 1520, both admissible. In particular the literal degree 21 arises at t=9 and fails the spectral integrality test, whereas degree 7 arises at t=5 and is realized. See the [historical spectral theorem](https://doi.org/10.1142/9789812796936_0038).

The statement that no triple after (5,12,13) is realized in this correspondence is equivalent to degree-57 nonexistence. There is no known equivalence with [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), which in addition to the known exclusions at 7 and 21 asks for **all other** positive odd Hamiltonian-path counts. In the odd-cycle packing formula of [Grinberg and Stanley](https://arxiv.org/abs/2307.05569), the full collection of odd directed cycles supplies the Hamiltonian count. Replacing the full collection by distinguished marks preserves isomorphism invariance of the **marked** object, but changes the statistic. The repo's [exact marked Moore criterion](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) also proves that a Moore graph cannot be the disjointness graph of all odd directed cycles of a tournament. The marked scalar 377001 already occurs as an unrestricted Hamiltonian count, and its ordinary realization is not a Moore certificate. Similarly the previously reviewed [ordinary finite spectrum](../../../session203/coverage-recertification/README.md) already covers the near values below.

## Near equality: the missing star is forced

Let G be a simple graph of girth at least five on n=d²+1 vertices, with max degree at most d. Define t(v)=d−deg(v), S={v:t(v)>0}, and m=nd/2−|E(G)|. The total deficit is 2m.

**Theorem.** If m≥1 and t(u)=m at one vertex u, then G is exactly a Moore graph with the m edges of a star at u deleted, and the completion within the degree cap is unique.

Proof. A regular vertex not adjacent to any deficient vertex reaches all n vertices by distance two, since the radius-two branches are disjoint and its neighbors are all regular. Thus every vertex missed by u is in the union of the closed neighborhoods of S other than u (vertices in N[u] cannot be missed).

The number missed by u is exactly
    d t(u) + sum_{v in N(u)} t(v),
by counting the two-step tree with no repeated endpoints. There are at most m other deficient vertices, since their total deficit is m. Each has closed neighborhood of size at most d. Hence the number missed is at least dm and at most dm. Equality forces exactly m other deficient vertices, all of deficit one, with disjoint closed neighborhoods, every point of which is missed by u. In particular each prospective leaf is at distance at least four from u, and the prospective leaves have pairwise distance at least three. Add every edge of the star. No new triangle or square can use just one new edge (the old distance would have to be at most three), or two new edges (the corresponding leaf distance would have to be at most two). The resulting graph is regular and attains the Moore bound. Only the deficient vertices can accept new edges, and all m missing edges must touch u, so the completion is unique.

Corollary: every one-edge-short girth-five graph with maximum degree at most d on this order has the unique completion. For larger m the statement does not handle dispersed deficits.

## When the degree cap follows from the count

Allow degrees greater than d. Put s(v)=d−deg(v), let L and H be the underfull and overfull sets, and write N=sum_{v in H} (−s(v)), P=sum_{v in L}s(v)=N+2m, h=|H|≤N. The local radius-two count implies each overfull u needs at least d(−s(u)) units of positive deficit from its neighbors. With a(v)=|N(v) intersect H| for v in L, summing gives
    dN ≤ sum_{v in L} s(v)a(v) ≤ dP−sum_{v in L}s(v)²,
because a(v)≤d−s(v). So sum s(v)²≤2dm. Girth at least five bounds the common neighbors of any pair of vertices in H by one. Thus
    sum_{v in L} a(v)² ≤ dh+N+h(h−1) ≤ dN+N².
By Cauchy, if N>0 and d>2m then (d−2m)N≤2dm. An overfull vertex requires P≥d. These inequalities exclude overfull vertices at d=57 for m≤10 and also m=11: only N=35 and P=57 remain, in which case each overfull vertex has excess one and must be adjacent to every underfull vertex. There are at least two underfull vertices since sum s(v)²≤1254<57²; this forces a square. At d=7,m=1 the same inequalities give N≤2 and P≤4<7. For d=57, m=21 still needs the explicit cap assumption in the theorem.

## Exact marked realizations with two extra sites

Mark n odd directed cycles in a tournament. Make two marks adjacent in the disjointness graph iff they share no site. Assume this graph has no triangles and no squares. There are no packs of size greater than two; hence Z(2)=1+2n+4|E(G)|. With max-degree cap d and a marked vertex of disjointness degree d−m, the exact target
    Z(2)=1+2n(d+1)−4m
is **equivalent** to a degree-d Moore graph, for odd d≥3 and 1≤m≤d. The forward implication is the missing-star theorem above.

For the reverse direction start from the ordinary neighborhood-marks of a Moore graph (each open neighborhood has size d; two share at most one site). Pick u and m of its neighbors as leaves. Add two new sites z,w to the support of u and to every selected leaf support. Put the arc z→w consecutively in each affected cycle, and put the consecutive block z→w→u in every affected leaf cycle. Two selected leaves share exactly the old site u because their old common neighbor was u. They share the same orientation on the consecutive block. The center support and a leaf support were disjoint and now share z,w; their common prescribed arc agrees. Other pairs share at most one site as before. Thus all arcs can be oriented simultaneously. The only new intersections remove exactly the chosen star from the disjointness graph; the odd supports now have lengths d or d+2 on n+2 sites.

At d=57 the exact marked thresholds are 376997 (m=1), 376973 (m=7), 376917 (m=21), versus 377001 (m=0). These are not statements that the respective ordinary Hamiltonian counts are forbidden. The distinction is exact.

## A genuine size obstruction for 7 and 21

The just-described marked star defect **cannot** occur for 1≤m≤d−2 with exactly n host sites and with every cycle supported on exactly d sites and every two supports meeting in at most one site. This is true even conditional on Moore existence; it is an obstruction to that encoding.

Let B be the support matrix and write the site degrees as d+s_x. Then sum s_x=0, and the pair intersection count gives
    sum_x s_x² = 2m.
Indeed |E(G)|=binom(n,2)−sum_x binom(d+s_x,2). In each support, the sum of the s_x equals that marked cycle's disjointness degree deficit, since its intersecting fellow marks are counted by summing (site degree−1) over that support, without duplication. Thus the central support has sum m, and its outside has sum −m. Consequently sum s_x²≥sum |s_x|≥2m with equality. Every site deviation is 0 or ±1; all m positive sites are inside the central support, all m negative sites outside. Any other support contains at most one positive site by linear intersections with the center. Every support containing a negative site must contain a positive one as well, since every support's degree deficit is nonnegative. A negative site has frequency d−1, and any particular positive site can occur with it in at most one support, again by linear intersections. Therefore d−1≤m, contradiction in the stated range.

This rules out the uniform linear 3250-site realization of both the 7 and 21 star-defect targets, while the conditional construction works on 3252 sites with variable odd widths. It does not show that 3252 is minimal among all encodings.

## Controls

Run node audit.js to verify the short-star inverse and orientation consistency for every nonempty star subset at every vertex of Petersen (70 controls) and Hoffman–Singleton (6350 controls). The proof is uniform and does not assume either graph's automorphisms. The most direct next extension is to replace the one concentrated center with two marked centers and test whether the missed closed neighborhoods still force a unique completion, or allow truly new near-extremal disjointness graphs.
