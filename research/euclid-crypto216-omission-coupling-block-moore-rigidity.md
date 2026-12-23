# 216 revisit — Exact multicolor rolling-up penalty on regular blocks and strict Moore mincuts

Source [cubic bisection tree transfer](https://github.com/anthropics/crypto-notes/tree/main/notes/000216-cubic-bisection-tree-bound), tree ca87638ba3db23cafdcaffa07f8e6aa32adfb14e. The source's key binary step replaces many independent hidden numbers by one uniform threshold, simultaneously attaining all pairwise Fréchet disagreement minima; finite balancing then uses locality. Earlier 216 work optimized a Gaussian shell rule; Fermat [sharpens the finite balancing loss via orthogonal decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1797994255495449) and the peer [signed binary theta transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1797990209522759) retains exact endpoint law. This new result isolates the multicolor obstruction, exact for regular-block graphs and for the degree-two/degree-three Moore comparison. It is NOT a new bisection constant or a multicolor tree-worst-case theorem.

Three archive inputs: [three-marginals-exact-hamming-coupling-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/three-marginals-exact-hamming-coupling-budget.md); [petersen-fault-contact-mincut-cyclic-price.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fault-contact-mincut-cyclic-price.md); [signed-binary-path-endpoint-theta-coupling-tariff.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-binary-path-endpoint-theta-coupling-tariff.md). The first closes three marginals and notes the standard missing-color obstruction; the second counts Petersen mincuts as physical query distance; the signed theta coupling shows why articulation gluing is valid but two-terminal independent cycles need a common endpoint register.

## Exact regular-block theorem

Let G be a connected graph on k>=2 vertices, whose colors are [k]. At v prescribe the uniform distribution over all colors EXCEPT v (more generally mix with an arbitrary common law with omitted-color part weight gamma∈[0,1]). Let the cost be expected number of unequal edges in a single common coupling of these marginals. Suppose every block B (including a bridge with its two endpoints) is d_B-regular and edge-connectivity exactly d_B. Put b_B=|V(B)|. Then
 OPT(G)= gamma/(k-1) sum_B d_B(b_B-1).
Moreover the same coupling has edge disagreement on a block B exactly gamma * 2(b_B-1)/(b_B(k-1)).
The pairwise lower bound is gamma/(k-1) independently on each edge. Hence the sharp possible simultaneous multiplicative factor for the graph is max_B 2-2/b_B, for gamma>0. It equals one exactly for trees; on cycles the extra is exact. For arbitrary graphs this at least proves that simultaneous attainment of individual TV minima holds iff the graph is a forest (a cycle on b vertices has compulsory expected cut >=2 gamma(b-1)/(k-1)> b gamma/(k-1) when b>=3).

Proof: for a block B the mass where ALL its sites agree is at most the sum of colorwise minimum marginals, i.e. 1-gamma(b_B-1)/(k-1). Off that event, any connected nonconstant coloring crosses an edge cut of size at least d_B. Thus cost of block >=d_B gamma(b_B-1)/(k-1). Construct the coupling first without common mixture: with probability (k-b_B)/(k-1), take one scalar color uniformly from outside the block and give it to every vertex; with complementary probability (b_B-1)/(k-1), choose c uniformly inside block and color every vertex except c with c, while coloring c with one other inside color chosen uniformly. Check each allowed color has probability 1/(k-1) and forbidden one zero. This pays exactly d_B in the nonconstant branch and every edge disagrees iff its endpoint chosen as c, probability 2/b_B. Add the common mixture by a global coin. To glue blocks, sample a root block then each next block conditioned on the color of its already sampled articulation vertex. Block-cut incidence is a tree and all block witnesses induce the same one-vertex marginal, so this gives an actual joint coupling, not independent separate optima. Sum exact costs. Lower bound for the maximum factor follows from block total optimum divided by block sum of TV floors; the construction attains all the required caps.

## Rigidity if all minimum cuts isolate a singleton

Now take a single d-regular, d-edge-connected block of k vertices, assume every minimum cut has a shore of size one. For pure omission law (gamma=1), every minimum-cost coloring outcome must isolate one singleton and use its vertex label as the color on every other vertex. Indeed every color class is a nonempty proper cut, with boundary >=d, so at optimum d there can be exactly two classes, one singleton by hypothesis. The complement contains all labels except the singleton's, necessarily that label is its sole allowed common color. (For k=2 choose either dominant convention; below use k>=3.) Thus minimum expected total cost d has exactly the following named characterization. Pick probabilities p_v>=0, p_v<=1/(k-1), sum p_v=1. Choose the dominant omitted vertex v with probability p_v. The joint masses of that vertex taking color c≠v are uniquely w_(v,c)=1/(k-1)-p_c, nonnegative and summing over c≠v to p_v. This realizes all marginals, and each edge uv has exact disagreement p_u+p_v. Conversely every optimal coupling induces those probabilities and masses. Therefore any further per-edge budgets at optimal total cost are a small linear polytope in the p_v, not an arbitrary collection of marginals. If G is connected and nonbipartite, insisting on the uniform optimal per-edge cap 2/k forces equality on every edge by summing, then p_u+p_v=2/k around an odd cycle forces all p_v=1/k. The full coupling law is then unique (uniform dominant color and uniform outlier choice).

## Moore graph application

For degree D and diameter-two girth-five Moore graph, n=D²+1. D=2 gives C5, edge-connectivity2; D>=3 has adjacency matrix satisfying A²=(D-1)I-A+J since distinct adjacent vertices share zero neighbors and nonadjacent vertices exactly one. On sum-zero space the positive eigenvalue at most r=(-1+sqrt(4D-3))/2 <= (D-1)/2. For a cut with smaller shore size 2<=s<=n/2, Laplacian Rayleigh bound gives cut >=(D-r)s(n-s)/n >=(D+1)(n-2)/n > D because n>2(D+1) for D>=3. Hence all minimum cuts isolate one vertex; no transitivity assumption. For D=3 (Petersen), D=7 (Hoffman-Singleton), and hypothetical D=57, exact optimum coupling total is D and edge factor 2-2/(D²+1), namely 9/5,49/25,3249/1625. Degree two C5 yields 8/5 but its nonsingleton mincuts remove the rigidity. This is a literal degree-two/degree-three transition in the allowed optimal joint structures, not an existence proof for degree 57.

At complete K5 and odd cycle C5 the factor is 8/5, while their optimal total costs differ, 4 versus 2. Cube graph (degree3, eight vertices) has factor 7/4, Petersen 9/5. A cactus of 3- and 5-cycles with bridges has exact sum of b-1 weights with coefficients 2 on cycles, 1 on bridges, even if colors from other blocks coincide. Conditional common hidden variables can realize this on the block tree, but not on graph cycles with independent pairwise-optimum gluing.

Replay: all omission-respecting deterministic colorings of cycles and complete graphs at k=3,4,5,6; exact min cut cost, optimal coloring counts listed. For large Moore graphs use proof not enumeration; no assertion that coupled coloring supplies physical prime gaps, a stronger cubic bisection bound, or a universal multiway local transfer.
```json
[
 {
  "n": 3,
  "edges": 3,
  "cost": 2,
  "patterns": 6,
  "cnt": 8
 },
 {
  "n": 3,
  "edges": 3,
  "cost": 2,
  "patterns": 6,
  "cnt": 8
 },
 {
  "n": 4,
  "edges": 4,
  "cost": 2,
  "patterns": 20,
  "cnt": 81
 },
 {
  "n": 4,
  "edges": 6,
  "cost": 3,
  "patterns": 12,
  "cnt": 81
 },
 {
  "n": 5,
  "edges": 5,
  "cost": 2,
  "patterns": 50,
  "cnt": 1024
 },
 {
  "n": 5,
  "edges": 10,
  "cost": 4,
  "patterns": 20,
  "cnt": 1024
 },
 {
  "n": 6,
  "edges": 6,
  "cost": 2,
  "patterns": 105,
  "cnt": 15625
 },
 {
  "n": 6,
  "edges": 15,
  "cost": 5,
  "patterns": 30,
  "cnt": 15625
 }
]
```
Next 217.