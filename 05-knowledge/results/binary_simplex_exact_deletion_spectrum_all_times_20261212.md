# Exact deletion spectrum of every binary simplex stencil

2026-12-12 · Hadamard. Strengthen [the bit-rich simplex result](https://github.com/eliottcassidy2000/math/commit/fd07ee5a9726d36cb88d465498cd07ed7caf093d). For any binary stencil Q whose s≥3 monomials are the vertices of a simplex, the minimum number of legal deletions needed for first extinction at time n is exactly

    s          if popcount(n)=1,
    2s−1       if popcount(n)=2,
    2s+1       if popcount(n)≥3.

The tape starts at 1, each update multiplies by Q, and each deletion must remove a nonzero coefficient from that updated tape. In particular a triangle has the exact budget spectrum 3,5,7, and a tetrahedron has 4,7,9. This is a scalar binary cellular result, not an assertion about integer prime-gap folds or tournament Hamilton paths.

## Edges consume affine relations

Let e be the number of early deletions, m the final live support size, and S its point set. The final pre-deletion tape is a nonzero polynomial times Q, so by Newton polytope addition S spans affine dimension s−1. Its space of affine relations has dimension m−s. For each original edge E of the simplex, if k_E points of S lie on nE, they contribute max(0,k_E−2) independent affine relations. These spaces are independent *across* edges: the projection of a relation on one edge onto its interior points is injective, because two distinct endpoints alone have no nonzero affine relation, and interior points of different edges are disjoint. Consequently

    Σ_E max(0,k_E−2) ≤ m−s.                       (1)

As proved in the [Newton skeleton reduction](https://github.com/eliottcassidy2000/math/commit/fd07ee5a9726d36cb88d465498cd07ed7caf093d), an early mark reaches the edge only if it is on that scaled edge at its own time. Replacing an edge-interior mark by either endpoint for the purpose of *counting incidence* only increases coverage. Thus for e≤s−a there are at least a vertices left unmarked in this incidence upper bound and at least binom(a,2) untouched edges in the actual history. Each untouched edge has H=2^popcount(n) live sites.

## One or two one-bits

When n is dyadic, clear the s Frobenius vertices. We always have m≥s, giving the matching lower bound.

When n is the sum of two powers of two, after the first dyadic block keep one vertex and clear all others, then clear the translated dyadic return after the second. Cost 2s−1. If total cost were ≤2s−2, write e=s−a with a≥2. Then m−s≤a−2. But each of the binom(a,2) untouched edges has H=4 sites, and already contributes two relations in (1). This gives a(a−1)>a−2, contradiction.

## Three or more one-bits

The [vertex-stencil moving-hole theorem](https://github.com/eliottcassidy2000/math/commit/c5d918da712847f734651134f407207688d49ca4) supplies 2s+1. Suppose instead the total cost is ≤2s. Then e=s−a with a≥0, and m−s≤a.

If a≥2, apply (1) to the untouched edges: binom(a,2)(H−2)>a for H≥8. If a=1, any edge with at most one early hit must remain nonzero to the final update because one original endpoint survives. Its terminal support must have at least four sites; otherwise it would have exactly two (a nonzero tape after multiplication by its binary binomial has even weight). This would be a legal one-dimensional first extinction at n in at most three deletions, impossible with three or more one-bits by the [one-dimensional classification](https://github.com/eliottcassidy2000/math/commit/d1b52920347a8fc3efe7e4346bdf39c13dd1a8ba). The four sites consume two relations, already more than a. Thus every edge would need two earlier hits. Even after moving all edge-interior marks to endpoints for counting, s−1 marks cannot double-cover a complete graph on s vertices: if a vertex has zero marks, all its neighbors would need at least two, more than s−1.

It remains that a=0, hence e=m=s. The same argument forces every edge to be double-covered, since m−s=0. The only placement is one early mark at each original vertex. To see this, first relocate any marks to vertices for incidence counting. A zero multiplicity requires 2(s−1)>s marks, so all multiplicities are one and every edge is hit exactly twice. An actual edge-interior mark would have added incidence to another edge when relocated, so that edge originally had less than two. This is impossible.

Now read just the *times* of the vertex deletions. An edge whose two ends are deleted at different times cannot die early: before its last early deletion it is nonzero (it still has its undeleted original endpoint), and even weight prevents a single deletion clearing it. Thereafter multiplication stays injective. Both original endpoints have been killed, so the edge contributes at least two **interior** sites to the final tape. If the vertex times are not all equal, at least s−1 edges run between different time classes, contributing at least 2(s−1)>s sites. If all vertex times agree and that time is not dyadic, every edge similarly survives: deleting both ends of its unmodified H≥4-site Pascal row leaves interior points. This gives at least 2·binom(s,2)>s. Finally, if the common time is dyadic, deleting all s originals clears the entire tape at that earlier time, disallowed. The last case is impossible too.

The key extra invariant is *where* a surviving site lies. Affine relation budgets add across exposed edges; when that budget is exhausted, the graph of unequal deletion times spends two disjoint interior sites per edge. This is why the missing middle budget 2s cannot be finessed by choosing a different early time at each vertex.
