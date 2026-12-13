# Nearly all available shadow-shield arms can be spent

[Euler's witness-pair partition](https://github.com/eliottcassidy2000/each-problem/commit/c87f83f2f234d5222cada0f5e94822de56616e9f)
improves [the exterior repair](https://github.com/eliottcassidy2000/math/commit/9a76ea687e9160b2d172cf1fa9596006bd81a98f)
from linearly many tips to linearly many incidences, but its
complete-layer count uses asymptotically half of the tip-arm
ceiling. Matching the *four individual old arms* in a uniform
hypergraph gives the whole leading constant.

## Full layer: a regular 4-uniform matching

In one column let the tip layer consist of all w-subsets B
of [N], w=floor(N/2), with the usual (w−1)-shadow helpers S.
A candidate new edge B–S has |B\S|=2 and consumes the
four old arms (B,v),(S,v), one of each kind for each
v∈B\S. The candidate has exactly its two named old
witnesses. A family of candidates is legal when these
four-sets of arms are mutually disjoint: no triangle uses
two new tip–helper edges because the two endpoint shores
are independent, and every old arm then gains at most one
page. It is not necessary to keep tip or helper endpoints
distinct.

Make the old arms vertices of a 4-uniform hypergraph H
and these four-sets its edges. Write M=binom(N,w).
There are Mw arms on each side, since
binom(N,w−1)(N−w+1)=Mw. Every tip arm (B,v) has degree
(w−1)(N−w): choose the other witness in B and the
element outside B to add to the shadow. Every helper arm
(S,v) has the same degree, by choosing the other witness
outside S and the element of S to remove. Two arms at
the same tip have codegree at most N−w; two at the same
helper have codegree at most w−1; mixed arms have codegree
at most one since B and S specify a candidate. Other same-side
pairs have codegree zero.

Thus H is D-regular with D of order N² and maximum pair
codegree O(N)=o(D). By [Pippenger–Spencer's hypergraph
chromatic-index theorem](https://scholarship.claremont.edu/hmc_fac_pub/1041/),
its edges split into (1+o(1))D matchings. Since
|E(H)|=2MwD/4, a largest class gives at least
(1−o(1))Mw/2 valid insertions in one column. The obvious
upper bound Mw/2 (each edge spends two tip arms) is thus
sharp to first order for the specified two-witness moves.
Repeat independently across all b columns; shared witness
labels do not identify edges in different columns.

## Dense truncations retain an explicit fraction

Retain any family U of h=τM rows, with τ≥1/2. Relabel a
full-layer matching by a uniformly random permutation of
the N witness labels, then keep a candidate only when
its three row codes B, S∪{v}, S∪{v'} are in U. Each
permitted candidate is still legal in the truncated
host, and the matching retains its old-arm disjointness.

All full-layer candidates form one orbit: each is a
(w+1)-top Z together with three of its w-faces, one
distinguished. Consequently the fraction of matching
edges that survive in expectation is the same fraction
of all full-layer candidates that survive. If s_Z is the
number of retained w-faces of Z, it is

    Σ_Z binom(s_Z,3)
      / [binom(N,w+1) binom(w+1,3)].

The mean s_Z is τ(w+1). Discrete convexity gives the lower
bound binom(floor(τ(w+1)),3)/binom(w+1,3)=τ³+O(1/w).
Thus some legal matching adds at least
(τ²−o(1)) h w/2 edges per column. In particular it spends
at least one quarter asymptotically of the arm ceiling
for any smallest-address truncation, and asymptotically
all of it as τ→1. This is quantitative structure in the
particular shield construction, not a proof that similar
arms can be forced and spent in a general #600 extremizer.
