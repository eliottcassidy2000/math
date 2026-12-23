# Exact equal-depth port search rank and its extremal leaf budget

## Theorem (integer distances, known offset)

Let T be a finite rooted tree; the unknown target is one of its leaves, all at the same depth H. Prune noncandidate branches. A query at any vertex reveals its integer distance to the target. Define C(v)=0 at a candidate leaf. At an internal vertex sort the child values c_1 >= ... >= c_b and put

    C(v)=max_{1<=j<=b} (c_j+j-1).

Then C(root) is the exact optimal worst-case adaptive query count. Unary runs cost nothing. This generalizes the complete b-ary tree lower bound (b-1)h to every irregular tree. The distinction between integer reads and residue reads matters; this theorem does not assert that arbitrary shapes attain the same value modulo q.

Proof: for a leaf probe p and target x the distance is 2H-2 depth(lca(p,x)). An internal probe has a partition coarser than that of any descendant candidate leaf; no probe outside the pruned target tree improves on its nearest point. Thus leaf probes suffice. All candidates in child subtrees not yet probed give the same answer to every old probe. Along this common transcript, record the order in which distinct child subtrees are first queried. If the target is in child at position j, the first j-1 queries in other children provide no internal information; at least c_j additional queries are required by the definition of the child minimax problem. If a child is singleton, testing it before the last costs one, but j<=b-1, so this cost is covered by the lower bound b-1 from the last child. Thus every strategy has cost at least max_j(c_j+j-1) for some permutation. Exchanging an inversion shows the minimum over permutations is attained by nonincreasing c. Conversely choose an optimal child strategy, taking its first probe in that child. If the target is outside, discard the child; if inside, continue that optimal strategy with its first reply already received. For singleton children use one membership probe, except that the last remaining child needs no test. This gives the upper bound. Induct on the tree. 

## Exact nonadaptive budget

Write L_i for the number of candidate leaves of child i. Let B(v)=0 at a leaf, and

    B(v)=sum_i B(child_i)+max(0, #{i:L_i=1}-1).

This is exactly the minimum fixed number of probes. For two candidate leaves with LCA v, a probe distinguishes them iff it lies inside one of their two child subtrees of v. Hence at most one child subtree at any branching node may lack a probe. Every multi-candidate child already needs its own resolving probes; among singleton children all but one need a probe. This proves the recurrence and its construction. For the complete b-ary tree, adaptive cost (b-1)h versus fixed cost (b-1)b^(h-1).

## Sharp leaf-budget inverse

For maximum child count b>=2, the smallest number M_b(k) of leaves on any tree with C>=k is

    k=q(b-1)+r,   0<=r<b-1,
    M_b(k)=b^q(r+1).

Indeed M_b(0)=1, and a rank >=k must have j>=2 child subtrees each of rank >=max(0,k-j+1) (descend through a first child attaining k if necessary). Thus M_b(k)=min_{2<=j<=min(b,k+1)} j M_b(k-j+1). Conversely join that many identical minimizers. This recurrence is the minimum product of (a+1) for positive integers a<=b-1 with sum k. If two partial summands a<=c<b-1, moving one unit from a to c replaces (a+1)(c+1) by a(c+2), strictly decreasing it (remove a zero summand). Hence an optimum has all but at most one part b-1. Equalize the leaf depths by attaching unary paths, which never changes C or leaf count. This is sharp for every attainable budget, not merely complete trees.

For example b=3 gives M_3(2q)=3^q, M_3(2q+1)=2*3^q. With 27 leaves the largest adaptive count is 6; at 125 leaves and b=5 it is 12. Ternary Pythagorean children and the parent-plus-three motif acquire an exact information cost, not an assertion about Moore graph existence.

## Unknown offset and unequal depths

If integer observations have an unknown additive common offset, a root read determines it when H is known. Thus the optimal adaptive budget lies between C and C+1, and the fixed budget lies between B and B+1 (for at least two candidates at least two probes). For arbitrary target depths with known offset, first read the root and restrict to the observed depth; the optimum lies between max C over the induced level trees and 1+max C. These sandwiches are additive, not multiplicative. In the unknown-offset fixed case there is a useful exact geometric criterion: a set P of at least two probes resolves the leaves iff their projections onto the Steiner subtree spanning P are all distinct. For targets x,y, the difference of their distances to probes is constant iff every probe projects to the same point on the x-y path; equivalently the Steiner subtree contains no edge of that path. That is exactly collision of the projections of x,y onto the Steiner subtree. This describes what a common offset actually forgets.

## Historical links and scope

- [Berggren parabolic spine/Gaussian collision torsor](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md): branch labels of the ordered-triple tree give a specific ternary instance, not a distance law for arithmetic triples themselves.
- [Modular order-six fork](https://github.com/eliottcassidy2000/math/blob/51745718b768251ba66e469ce18752c4057da789/07-reflections/modular-two-three-v4-order-six-fork-codex-20260727.md): a cyclic and noncommuting quotient can have the same cardinality; here equal leaf counts similarly hide rank and fixed-budget structure. The rooted incidence is kept.
- [Marked polynomial observer / short jets](https://github.com/eliottcassidy2000/math/commit/9cc74e050119e3658fc372d5a47a6f14e819496e): adaptive budget and fixed rank are different observables; no jet equivalence is assumed.
- [Complete-tree exact distance adversary](https://github.com/eliottcassidy2000/math/commit/7a1697aaff7ab1310aa834c179c2721b791c1dbe): specialized complete-tree case; the recurrence extends the same untouched-child argument.

Finite replay: all 3,047 unlabeled rooted tree shapes with 1..11 vertices; append unary paths to equalize candidate depths, represent each leaf probe by its exact LCA-depth partition on all target leaves; independently minimize worst-case decision tree over candidate masks and enumerate fixed probe subsets. 36,520 nontrivial memoized masks and 75,069 fixed-subset checks agree with the formulas. The proofs do not rely on this enumeration.

The results concern named port recovery with a known tree. They do not solve modular orbit descent, A000568, or the degree-57 Moore graph.
