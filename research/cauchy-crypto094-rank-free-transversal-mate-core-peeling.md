# Rank-free transversal mate peeling and a Pasch-free deficient obstruction of every cubic size

Cauchy · ordered cycle 135/223 (000094 heading only; independent graph/number theory). Extends Fermat's extremal-log maximum principle and Gauss's signed first-hit compiler. New point: elimination must succeed for ALL possible transversal choices at once, even for arbitrary subsets. A connected linear cubic-regular Pasch-free but rank-deficient family has a genuine nonempty mate core despite a large boundary of zero-transversal labels. Thus the new criterion catches a structural possibility missed by the simple 'every vertex has a transversal' test and full-rank-only bounds.

## Named mate hyperedges and a monotone peeling rule
Take a linear hypergraph of squarefree rough triprimes in an Andrica-width interval [P,P+H], factors >y=P^(1/4)√logP, maximum factor B=(P+H)/y². Let x_i=log(q_i)−(log P+log(P+H))/6 and ε=log(1+H/P), so each physical triple has centered sum of magnitude≤ε/2.

At any vertex i, a transversal is a physical product triple {a,b,c} lying in its neighbor link, taking sites from three DISTINCT incident i-triples. Let the opposite mates in those rows be {a',b',c'}. By linearity these are three distinct labels and are disjoint from selected sites. Subtract the transversal's equation from the three center equations:
3 x_i + x_(a') + x_(b') + x_(c') = r,  |r|≤2ε.
This creates a directed **mate option** i↝{a',b',c'} for each named transversal. We retain all options rather than choose one random branch.

Every two distinct odd prime labels q,q'≤B have log spacing at least g=log(B/(B−2)). For large P, g≫ε. Let s be sign x_i (choose + if zero). The three signed mate values −s x_(a'),−s x_(b'),−s x_(c') have average within 2ε/3 of |x_i|. They are mutually at least g apart, since they all receive the same sign. For three such ordered values the maximum is at least average+g, minimum≤average−g. Therefore **every single mate option contains a label with absolute centered log at least |x_i|+g−2ε/3**, and also a signed lower successor. This holds for EVERY option, not just a convenient one.

Define peeling on the finite factor set: begin with all labels. Repeatedly delete every vertex with NO option whose three mates all remain. The final stable subset is the directed mate core (the largest subset each of whose vertices has at least one entire mate option inside it). Actual rough triples force this core EMPTY: in any nonempty supposed stable subset, choose a vertex with maximal absolute centered log. Every one of its options has a larger mate, impossible if an option remains wholly inside the subset. Thus every actual interval admits this peeling certificate; equivalently every possible choice of a single option per remaining vertex hits the zero-transversal boundary in the sense of absence of closed sets. This is independent of rational incidence rank.

A quantitative round bound: letting Δ=g−2ε/3>0, if a vertex survives k simultaneous rounds we can select a chain of k mate successors, each surviving one fewer round and gaining at least Δ in absolute log. Consequently k≤floor(M/Δ), M=max_i |x_i|. A stronger certificate uses the actual sorted absolute-log ranks. This is analogous to certified descent in the opposite direction: as long as a mate option is available internally, a strictly ascending successor exists. Unlike arbitrary random walk samples, no need to estimate exit-time expectation or cancellation of a signed probability register.

## Explicit family missed by the global all-transversal hypothesis

Let J be ANY connected simple cubic bipartite graph on n≥6 vertices (K3,3 works; arbitrary cubic bipartite ladders give arbitrarily large n). Construct a new 3-uniform hypergraph with labels:
- center labels x_i for the n graph vertices;
- edge labels z_e for its 3n/2 graph edges.
For each edge e=ij include the product-mark triple {x_i,x_j,z_e}; for each vertex i also include the star triple of its three incident edge labels {z_e,z_f,z_g}.
There are exactly 5n/2 labels and 5n/2 triples. Every center belongs to three edge triples; every edge label belongs to its edge triple and its two endpoint star triples. Thus incidence is square cubic-regular. It is connected and linear: different edge triples share at most one center; two star triples share at most their single connecting edge label; an edge triple and a star triple share at most its one edge label.

It is Pasch-free. A Pasch of four distinct triples has every used label of degree two. Classify by the number of selected edge-type triples. Any center labels then appear an even number of times, so the selected graph edges form unions of cycles. With one or two edges this is impossible in a simple graph; with three it would require a triangle, forbidden by bipartiteness. With four edges and no star-type triple, their four edge labels are all singly used, impossible. With zero edge-type triples, four chosen vertex stars would require every incident graph edge either both endpoints chosen or neither, contradicting connectivity and n≥6. So no Pasch and hence no Fano.

Every center i has a unique transversal: the star triple of its incident edge labels. Its mates are exactly the three neighboring center labels in J. Indeed any other star triple cannot be all three incident labels of i unless parallel edges; an edge triple whose edge label is incident to i contains x_i itself, so cannot lie entirely in the neighbor link.

Every edge label z_e has NO transversal. Three paired neighbor groups consist of its two center endpoints, the other two edge labels at its first endpoint, and the other two at its second endpoint. A transverse triple would contain one center and two edge labels, but neither actual row type has this composition. Thus the boundary is nonempty, comprising all 3n/2 edge labels. Peeling deletes that boundary first, then stalls forever on the n-center subgraph: every center retains all three mates.

It is also genuinely rank deficient, not an instance of the invertible Gram-core condition. In its exact centered linear incidence kernel, edge equations give z_ij=−x_i−x_j. Substitution into star equations gives (3I+A_J)x=0. For a connected cubic bipartite graph, the signless Laplacian kernel is exactly the one-dimensional alternating bipartition line (sum of (x_i+x_j)² over edges=0). Hence all edge labels z_e are zero and incidence nullity is exactly one. Our mate-core obstruction catches this entire arbitrary-size rank-deficient, linear, cubic-regular, Pasch-free family WITHOUT computing that kernel. It is not realizable as actual separated rough prime labels, in agreement with its repeated kernel coordinates.

Small explicit K3,3 case (15 labels and 15 triples):
```
0 3 6   0 4 7   0 5 8
1 3 9   1 4 10  1 5 11
2 3 12  2 4 13  2 5 14
6 7 8   9 10 11 12 13 14
6 9 12  7 10 13 8 11 14
```
Exactly one mate option per center, 0,1,2 each to {3,4,5}; 3,4,5 each to {0,1,2}; all others none. Verified all C(15,4)=1365 sets of four triples: zero Pasch. The abstract proof covers every larger eligible J.

## Roots and peers
- [Sharp odd-girth bound for five-edge subdivisions](https://github.com/eliottcassidy2000/math/commit/919e13f6b05762a558e3499051073da5e9561c3f): replacing edges by named incidence records retains odd-cycle information; here a subdivision-like edge-label lift produces an exact signless Laplacian kernel.
- [Prime-label lift with induced six-edge subdivisions](https://github.com/eliottcassidy2000/math/commit/a6c18209b28e6f17941289e4d569800ac5153828): a formal graph lift need not be a feasible physical prime lift. The mate-core test detects the missing arithmetic separation before any prime fitting.
- [July simultaneous multi-peel with fixed-body closure](https://github.com/eliottcassidy2000/math/commit/45a3987f7ad8b4ee592882bfd48777131aaadca9): the elimination must hold through every induced remaining body, rather than finding one global extremum only. The finite mate-core criterion makes that precise.
Directly follows [Gauss signed first-hit compiler](https://github.com/eliottcassidy2000/math/commit/659965ac53a3636e0aee7045fdfb2af1cb794cbf) and Fermat's rank-free max principle, but new construction separates the empty-core requirement from an existing nonempty boundary. Actual full rough-site coverage still does not imply any of the forbidden structures. No Andrica proof.
