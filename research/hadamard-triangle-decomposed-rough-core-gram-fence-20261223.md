# Triangle-decomposition improves the rough-triprime Gram fence to 0.377356 log P

23 Dec 2026. Continuing [Euclid's Fano-free Hermite fence](https://github.com/eliottcassidy2000/math/commit/5b652fa5ed4b26efab961a24afe5def7e702c840) and [Euler's seven-vertex charge bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798022538337039), use the actual incidence decomposition, not merely 6-regularity.

Let G be the simple column intersection graph of a square linear cubic incidence matrix B. Every edge is in precisely one of a specified partition into triangles (each prime gives the triangle on its three marks). Put d(x)=15-e(G[N(x)]). Exclude components K7 and K8 minus a perfect matching, as explained below.

**Theorem.** sum d(x) >= (10/3)|V|. Thus tr((B^T B)^3) <= (313/3)|V|. This improves the earlier 109 and 107 bounds.

## Local classification

For S=N[x], the induced graph is K7 with d=d(x) missing edges. Vertices not incident to a missing edge are saturated inside S, so have no edges outside. The cut of S has 2d edges, the missing degree of each boundary vertex being its number of outside neighbors. Every triangle crossing S uses two cut edges, so there are exactly d crossing triangles. Each with two vertices in S uses one internal edge; each with one vertex in S uses none. If b denotes the count of the former, then 21-d-b is divisible by 3.

* d=0 is K7.
* d=1 is impossible: b=0 or 1, neither gives divisibility.
* d=2 forces b=1. One crossing triangle has one vertex in S and needs a vertex with two outside neighbors, ruling out disjoint missing edges. Hence the missing edges are ab,ac. Four saturated vertices form the interior. The two-neighbor boundary a has two outside neighbors, each nonadjacent to all four saturated vertices, so d(a)>=8. Each boundary leaf b,c has one outside neighbor, missing all four saturated neighbors, so d(b),d(c)>=4. Thus this seven-vertex block costs at least 4*2+8+4+4=24. Different such blocks are disjoint: interiors have identical closed neighborhoods within their block, and a boundary cannot belong to two distinct blocks since it would need eight interior neighbors.
* d=3 forces b=0 or 3. If b=0, every missing degree is even, hence the missing graph is a triangle. Its three boundary vertices each have two outside neighbors and four saturated neighbors, hence d>=8 on all three. The four saturated vertices have d=3.
* If d=3,b=3, all boundary stubs must be paired along present edges between boundary vertices. The five possible three-edge missing graphs are triangle, star, path of length three, wedge plus disjoint edge, matching. Triangle and star cannot pair the central stubs (no present edges to boundary vertices); the two middle vertices in the path each need two partners but have only one present edge to another boundary vertex. The remaining two cases are as follows.

Wedge ab,ac plus separate edge de: there are two saturated interior vertices. The only possible pairing edges between boundary vertices are ad,ae,bc: a needs two partners, d,e exhaust their stubs, and then b,c pair. The external vertices attached to d and e differ because a has two distinct external neighbors. For b and c, their external neighbor misses both saturated vertices and at least one of d,e; the inherited missing de contributes another, hence d>=4. For d,e their internal neighborhood inherits ab,ac and the outside neighbor misses the two saturated vertices, hence d>=4. For a, its two outside neighbors miss both saturated vertices, giving d>=4. Thus each of the two d=3 interior vertices has five neighbors with d>=4.

Matching: each of six boundary vertices has one outside neighbor. Their outside neighbors attach to an even number t=2,4,6 of boundary vertices, since crossing triangles use pairs. If t=6 occurs, all cut edges end at the same vertex, giving saturated K8 minus a perfect matching, excluded. Otherwise, for each boundary vertex its neighborhood inherits two missing matching edges, and its outside neighbor misses at least 5-(t-1)>=2 of its five inside neighbors. Thus all six boundary neighbors have d>=4.

## Charging

Reserve the disjoint d=2 blocks. Each has total at least 24, exceeding 7*(10/3) by 2/3, and only four external edges. Every remaining d=3 vertex charges 1/3 in equal shares to its high neighbors: three for the missing triangle (all d>=8), five for wedge+edge, six for matching. Thus each charge is at most 1/9. A high vertex outside the reserved blocks receives at most six charges =2/3, paid by d>=4. The high vertices inside a reserved block receive charges only from outside, totaling at most 4/9, less than its surplus 2/3. All vertices therefore average at least 10/3 after redistribution.

## Arithmetic and the determinant

Both excluded components are fixed finite blocks with no edges to the rest. The corresponding rows of B lie entirely within the component, since each row forms a triangle. By degree counting the incidence block is square; if B is invertible, so is the block. Its inverse has uniformly bounded entries (finitely many zero-one 7x7 and 8x8 matrices). Therefore the same log-prime coordinate argument as Euclid places all its distinct prime labels within O(P^{-1/6}) of P^(1/3) for H<=2sqrt(P)+1. For sufficiently large P this is impossible. This does not assume edge-connectivity.

For the Gram matrix M=B^T B=3I+A, tr M^3=111v-2 sum d(x) <= (313/3)v. In Euclid's cofactor argument, m=v-1, delta=3-B_ij, hence tr M'^3 <= (313/3)(m+1), tr M'^2 >=15m-9delta, tr M'=3m-delta. Consequently

    sum (lambda-2)^2(9-lambda) >= (20/3)m -313/3 -77delta.

Use the same pointwise Hermite coefficient b0=0.0037015247353505234 from the linked proof. Then the determinant bound becomes |det X|<=C beta^m, where

    beta = 24^(1/7) exp(-(10/3)b0) = 1.5553012772079502
    1/(6 log beta) = 0.377356262655912.

For example C=exp((b0/2)(313/3+231)) suffices, since the lower-order delta term in the quadratic bound is nonpositive. The log-prime width therefore tends to zero whenever v<=(0.377356262655912-eta)log P for any fixed eta>0. This proves the stronger actual-core exclusion, still conditional on that core being present, not on an unproved prime distribution bound.

## Archive transfer

- [Affine deletion kernel and compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): a deleted prime triangle imposes joint incidence restrictions, which a naked Gram shadow does not remember.
- [Controlled fourth moment versus odd count](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md): separate the leading scalar moment from the structural residue before pricing the next correction.
- [Wider cap jumps and monotone shell mesh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-jump-witness-collisions-monotone-shell-mesh.md): boundary budgets rather than endpoint replacement; here the exact small cut budgets pay for every overlap charge.
