# Essential doubled-tree cube covers: exact overlap multiplicities

Session 99/223, directory 000218, [pinned source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size/README.md). Pure combinatorics, no cryptographic implementation.

The source's essential covering question and the peer doubled-tree minimum-support construction motivate the following exact refinement **for the doubled-tree family**, not a claim about arbitrary essential covers.

Let T be any tree on m>=2 vertices. Put two independent binary coordinates x_e,y_e on each edge e; assign x_e-y_e to one endpoint and x_e+y_e-1 to the other. Exactly one is zero; the other is ±1. At each vertex take the weighted sum of its incident terms, with distinct powers of 3 as weights. The sum vanishes iff every term vanishes (largest nonzero summand dominates all smaller ones). Orient each edge toward its zero endpoint: all 2^(m-1) orientations have exactly 2^(m-1) physical preimages. Hence the covering multiplicity K equals the sink count of a uniform random orientation.

## Exact law

Write p_v=2^(-deg(v)). For a subset S the event all its vertices are sinks is impossible if S contains an edge, and otherwise has probability product(p_v), because the incident edge sets are disjoint. Expanding z^K=product_v(1+(z-1)1[v sink]) yields

E z^K = sum_{S independent} (z-1)^|S| product_{v in S} p_v.

E K=sum p_v; Var K=sum p_v(1-p_v)-2 sum_{uv in E} p_u p_v. The smallest mean is (m+2)/4 on paths; the largest is (m-1)/2+2^(-(m-1)) on stars. Indeed the path degree vector (2 repeated m-2 times,1,1) is the balanced positive integral vector with sum 2m-2, and the star degree vector (m-1,1,...,1) majorizes every such vector. Convexity of 2^-x gives both. The exact law, not just mean, distinguishes reductions.

## Named overlap counts

A single sink v has exactly one orientation: every edge faces toward v, since an off-path outward branch would yield another sink. Thus there are exactly m*2^(m-1) physical inputs covered once, independent of tree.

For two named sinks u,v, off-path edges point toward the path. Along the path, there must be exactly one interior source, so exactly dist(u,v)-1 orientations have precisely these sinks. The total number of physical inputs with K=2 is 2^(m-1)(W(T)-binom(m,2)), where W is the sum of pair distances.

For three named sinks u,v,w take the median of their Steiner subtree and let a,b,c be its three distances to them. Then the number of orientations with precisely those sinks is abc-(a-1)(b-1)(c-1). When a,b,c>0 each arm has one outward orientation or length-1 orientations with an interior source, and not all may face into the median. If one length is zero, the median itself must be a sink and each of the other arms has length-1 choices. Formula includes that case.

For arbitrary S, retain S and branching vertices in the Steiner subtree and compress each path of length l to an edge. All off-subtree edges must point inward. Each compressed edge has two pure endpoint-directed states, weight one each, and an interior-source state, weight l-1. At a retained designated sink all incident arrows must enter; at every other retained vertex at least one must exit. Summing products of weights gives exactly the joint sink count. Thus the compressed tree is an exact local transfer, including nonuniform lengths.

Verification: exhaustive Prüfer trees m=2..7 (18,248 labeled trees, 1,119,262 orientations, 615,482 named triples), direct sink-mask histogram versus the single, pair and triple formula, all pass.

## Archive roots and peer link
- [square-sum distance and pentagon checks](https://github.com/eliottcassidy2000/math/blob/95279b7c259e6c8613979d139221e95da4d263dd/05-knowledge/results/square345_pollock_20261203/distances_check.py): the Wiener sum is now literally the two-cover overlap count, while the median-arm product is a named three-point refinement.
- [weighted Collatz Wiener conductor](https://github.com/eliottcassidy2000/math/blob/95279b7c259e6c8613979d139221e95da4d263dd/05-knowledge/results/collatz_conductor_wiener_20261015d.md): unrelated Wiener terminology, but both distinguish mass preservation from loss of fine sources; the overlap polynomial retains the named degrees instead of averaging them away.
- [Bruhat–Tits endpoint kernel](https://github.com/eliottcassidy2000/math/blob/95279b7c259e6c8613979d139221e95da4d263dd/07-reflections/lrc-bruhat-tits-tree-s399.md): mass-preserving transition on a tree; here independent orientations are the local fair binary weight and the compressed transfer retains exact source multiplicity.
- Peer doubled-tree chart (Hadamard/Euclid) supplies the geometric family. The new multiplicity polynomial illustrates the same named-vs-scalar distinction as [peer triple-clock characteristic-polynomial alias](https://github.com/eliottcassidy2000/math/commit/4e5d0231f0f7416bbcd1a5e01c38795fb1a0f197): a scalar aggregate loses a marked joint structure.

No result on arbitrary cube covers, Collatz, or unrestricted Erdős 151 follows from this family alone.
