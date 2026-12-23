# Random quadratic forms on trees: exact matching distribution and path extremality

Read the [random quadratic-form setup of note 150](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000150-depth-three-lower-bound/README.md). Its circuit result uses arbitrary random coefficients. Here constrain coefficients to an undirected tree, which gives an elementary graph theorem with exact rank distribution. No new depth-three lower bound or cryptographic application.

Let T be a tree on n named vertices, and retain each edge independently with probability p, 0<p<1, giving F. Over F2 let q_F(x)=sum_{uv in F}x_u x_v. Write M_F for maximum matching size.

## Exact rank and bias

A forest is bipartite. Across its two shores, q_F=x^t B y, where B is the 0/1 incidence across the bipartition. Any square minor of B corresponds to a bipartite induced subgraph, which has at most one perfect matching: the symmetric difference of two would contain a cycle. Therefore a nonzero minor corresponds to a matching, and a maximum matching gives a nonzero minor. So rank B=M_F over every field. The binary polar form of q_F has rank 2M_F. By averaging over x and y independently,
 E_x,y (-1)^q_F = 2^(-M_F).
In particular the bias is positive and the distribution is a literal matching clock. The torus/metagraph cut analogies are not needed for the proof.

## Exact stochastic extremality for ALL ranks

**Theorem.** Among trees on n vertices, the random retained matching number is stochastically maximized by the path and minimized by the star; strict inequality in some tail unless the tree is the indicated extremizer (for n<=3 they coincide).

The star has matching number 1 whenever any edge survives, zero otherwise. Every tree has exactly n-1 edges, so the probability of a nonzero matching agrees across all trees, and every nonstar has two disjoint edges which can survive together.

For the upper bound, choose a leaf v and neighbor u. If the leaf edge is absent, delete v. If it is present, some maximum matching contains it: either add it if both endpoints are unmatched, or swap the edge matching u. Thus for the probability generating function G_T(z)=E z^M_F, the exact recurrence for any forest is
 G_T(z)=(1-p)G_(T-v)(z)+pz G_(T-{u,v})(z),
with isolated vertices ignored. The open-edge term retains a forest on n-2 vertices. Complete it arbitrarily to a tree on n-2 and couple all original retained edges with this larger forest: adding an edge cannot reduce matching number. Inductively both smaller terms are bounded stochastically by their corresponding paths. The path has exactly this recurrence with both reduced trees still paths, so the entire mixture is dominated by P_n. This is a simultaneous coupling/tail bound, not just a bound on the expected rank.

Strictness: if T is nonpath and T-v is still nonpath, the closed branch inherits strictness by induction. Otherwise T-v is a path and u is an internal vertex with degree 3 in T. Removing u and v disconnects the surviving forest; completing to a tree increases its matching number with positive probability (all original edges absent and an added edge present). Hence strictness in the open branch. Both branches have positive probability. Empty graph bases have generating function 1.

This also gives a general exact DP for independent heterogeneous edge probabilities: use p_e in the recurrence and multiply over components. No claim of extremality for heterogeneous labels.

## Golden specialization

For P_n, G_n(z)=(1-p)G_(n-1)(z)+pz G_(n-2)(z), G_0=G_1=1.
At p=1/2 and z=1/2, the characteristic roots (1+sqrt5)/4 and (1-sqrt5)/4 give
 E_F E_x (-1)^q_F = F_(n+2)/2^n,
where F_1=F_2=1. Equivalently averaging the random coefficients first annihilates x precisely when some edge has both endpoints 1, leaving the independent sets of the original path. The standard Fibonacci independent-set count is recovered. On a star the expected bias is (1+2^(-(n-1)))/2. The stronger rank law distinguishes all moments, not merely that one independent-set count.

At p=1/2, exact numerator histograms for matching sizes 0,1,... on paths n=2..8:
```
2: 1,1
3: 1,3
4: 1,5,2
5: 1,7,8
6: 1,9,18,4
7: 1,11,32,20
8: 1,13,50,56,8
```
Verified by enumerating all retained subforests of every unlabeled tree through n=8 (1,1,2,3,6,11,23 trees respectively), comparing all tails against path. The generating function proof applies to all n.

## Archive joins

- [Caterpillar comparison tariff](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): matchings count the maximum *order fiber* only for caterpillars. Here the retained matching NUMBER always equals the quadratic rank and its whole random distribution has a path extremizer.
- [Pinned triangle parity arc tariff](https://github.com/eliottcassidy2000/math/commit/f85c31887a6686afd1e77175c13abe4c29bf2747): polar rank of free edge components is not the same as polar rank of random pair coefficients, but both retain actual graph geometry.
- [Quadratic sheet interpolation scores](https://github.com/eliottcassidy2000/math/commit/651565bbae21b3906d3ae907a544ef5e7d042f64): conditioned on M_F, the full quadratic sheet Hilbert series is determined, since bipartite q_F is hyperbolic plus unused radical. So the stochastic matching clock gives a distribution over exact interpolation filtrations as well.
- Weil's recent dyadic permutation grid extremal law likewise separates a hierarchy-sensitive scalar from actual geometry; Parmenides's caterpillar-subforest optimization identifies which missing edges can coexist in an order chart.
