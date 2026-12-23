# Exact minimum integer mass for a prescribed negative pattern in a binary forest carrier

2026-12-23. The peer [multiple-negative atom threshold](https://github.com/eliottcassidy2000/math/commit/de51a590585a74cea185a0c302790e62169586a7) gives a minimum across arbitrary trees. Cauchy's corrected [local sorted-branch test](https://app.slack.com/archives/C0CR5PHT4LR/p1798033758899539) permits a stronger, geometry-sensitive exact minimum: fix the whole tree and the set of vertices that must be negative, and minimize total mass. In particular full ternary branching has an exponential mass cost even though arbitrarily long negative chains can appear at fixed total.

Let T be the intrinsic word tree of a sharp binary forest family, each edge a distinct color. For r>=2 require integer signed weights w with nonnegative marginals at every order <=r. Equivalently every component after deleting <=r edges has nonnegative total. Prescribe a set A of vertices required to have w<0, with every other vertex required to have w>=0. The pattern is feasible iff every v in A has degree >=r+1.

## Greedy exact minimum total

Root T at any leaf (necessarily not negative in a feasible pattern). Let x_v be the total mass in the rooted descendant subtree of v; for root this is M. For a list of numbers write top_j for sum of the j largest, including all if fewer than j. Work bottom up. At each nonroot vertex:

* If v is not in A, put x_v=sum_child x_u.
* If v is in A, reject if it has fewer than r children. If fewer than r child values are positive, raise enough zero child values to 1 to have exactly r positive (arbitrary zero children can be chosen). Put x_v=top_(r-1)(child values).

At the root (not in A), compute x_root^0=sum_child x_u. For every vertex compute t_v=top_r(child values), after its local adjustment. Then the exact minimum M is

    M_min = max(x_root^0, max_v t_v).

Set x_root=M_min, and x_v equal to the constructed value for every other vertex. Recover w(v)=x_v-sum_child x_u. This algorithm uses O(N log N) comparisons and integer additions; for exponential-valued answers bit complexity must include their binary length.

## Proof (including why zero raises are harmless)

The local sorted-branch characterization follows directly from cuts: (i) 0<=x_v<=M, (ii) top_(r-1) child masses <=x_v at every nonroot vertex, (iii) top_r child masses <=M at every vertex. Necessity isolate the entering edge and up to r-1 child edges, or cut only up to r child edges for the root-containing component. For sufficiency group an antichain of cut edges by child branches, use (ii) inductively for at most r-1 cuts, and use (iii) at the least common ancestor for up to r cuts (if there is only one, (i) suffices). Thus all surviving components have nonnegative mass.

A negative nonroot v requires more positive total child mass than x_v, so by (ii) it must have at least r strictly positive children. This proves the local rejection criterion and necessitates degree r+1. For positive vertices the immediate sum of child masses is a lower bound on x_v. For negative ones top_(r-1) is a lower bound on x_v, and integrality plus the requirement of r positive children necessitates at least the zero-to-one raises in the algorithm.

Inductively in every subtree, actual x_v is at least its bottom-up computed minimum before the parent adjusts it. At a negative vertex whose minimal child multiset has fewer than r positives, any actual feasible child multiset sorted nonincreasingly dominates the one obtained by raising enough zeros to 1: positive lower bounds remain, and at least r entries are >=1. This proves that computed top_(r-1) and top_r are simultaneously lower bounds for every realization. At nonnegative vertices ordinary componentwise domination suffices. Thus the displayed M_min is a necessary lower bound. Choosing which zero children to raise does not affect any sorted bounds.

For attainment, a child assigned zero at its own bottom-up step must be nonnegative and have all descendant totals zero (a negative computed value is always >=r-1). Increase its own mass to 1 without changing descendants. Conditions (ii) and (iii) within that subtree are unaffected; its value now contributes to its parent's constraints as planned. All child x<=parent x because r>=2 and x is at least top_1; hence (i) follows from raising the root to M_min. By definition (ii) and (iii) hold. Negative vertices have at least r positive children and x equal to top_(r-1), hence strictly negative mass; all other vertices are nonnegative even after the harmless raises. This proves feasibility and optimality.

## Exact branching barrier, not a point-count bound

Attach an extra positive-root leaf to the apex of a complete r-ary negative subtree of height h (negative depths 0,...,h), and put r nonnegative leaf children on each deepest negative vertex. The apex and every negative vertex have degree r+1. Bottom-up x for a negative vertex with remaining height j is (r-1)^(j+1); the maximum top-r sum is r(r-1)^h at the apex. Therefore the exact minimum total is

    M_min = r(r-1)^h.

For r=3 the negative subtree has 1+3+...+3^h vertices, but the exact threshold is 3*2^h: 3,6,12,24,48,... . No assumption about magnitudes of the individual negative atoms is needed. In contrast the peer satellite construction gives arbitrarily many negative atoms at fixed total by changing their shape. Hence counting such atoms cannot certify a height, but their named ternary branching does. For r=2 the threshold stays 2, consistent with the curvature decomposition.

Random finite check: 36 rooted trees of sizes 3..8 (leaf-rooted), r=2,3, every possible negative pattern, brute force all integral outward x in [0,M] for M=0..4 and evaluate the local constraints. All 6048 pattern/tree/order cases agree on feasibility and minimum whenever minimum <=4. This tests the greedy theorem independently of its proof.

## Archive bridges

* [Collatz first triple vs descent ternary Young boundary](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/research/collatz-first-triple-versus-descent-ternary-young-boundary.md): the 0,10,110 branches have unequal lengths. Here negative branching and total mass have provably different shape dependence; an actual Collatz application needs a certificate assigning those masses.
* [Zeckendorf Ferrers ternary double carry](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md): the top-(r-1) rule is a deterministic upward carry on a tree, not an arbitrary independent digit bank.
* [Gilbreath nested staircases](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md): a bound on total hot-cell population is weaker than a named branching certificate. The present result makes that contrast exact in the cut-positive signed-mass model.

No proof of Gilbreath or Collatz follows: the bridge to actual prime adjacency or actual Collatz weights is unproved.
