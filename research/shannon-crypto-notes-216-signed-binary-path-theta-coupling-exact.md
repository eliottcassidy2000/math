# Signed binary coupling through paths, cycles and multi-path seams

## Dedicated source 000216

[000216 cubic bisection](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound) transfers a localized binary tree rule through cover fibers by replacing independently read marks with a common quantile, preserving each one-site distribution and not increasing any same-direction disagreement. Locality gives variance control, then boundary moves rebalance. The stronger rule uses a Gaussian branch field, scalar two-ended conditional state, finite monotone messages and certified downward probability integration; the source obtains 0.1202N for extremely large cubic graphs. The appendix uses two-sided stable messages for selected free stars and pairs. Read abstract, intro, tree, trade, design, transfer, rule, stars, open; formal computations not independently rerun. The general shared quantile cannot simultaneously optimize signed constraints around an unbalanced cycle. We price that distinction exactly, for arbitrary binary marginals and positive edge weights.

## Exact path coupling with a named endpoint law

Let binary sites X_0,...,X_L have marginal probabilities p_i of 1. Each edge i has desired parity s_i∈{0,1} and positive weight w_i. An error occurs if X_{i-1} XOR X_i != s_i. Put q_i=p_i if the XOR of the signs up to i is zero, and 1−p_i otherwise. Thus after gauging the path, errors are ordinary disagreements of sites with marginals q_i. Define

    ell_i=|q_i−q_{i-1}|, V=sum ell_i, C=sum w_i ell_i, w*=min w_i.

Fix the physical endpoint joint law, determined by t=Pr(X_0 != X_L), with t in [|p_0−p_L|, min(p_0+p_L,2−p_0−p_L)]. Let T=t for even total sign parity, T=1−t for odd parity. Then the least total weighted error is EXACTLY

    C + w* max(0,T−V).

Every edge disagreement is >=ell_i, and by the triangle inequality their sum is >=T; this proves the lower bound.

For the upper bound first consider T<=V. Realize the gauged sites as measurable sets A_i of measures q_i in a nonatomic probability space, with each adjacent pair nested in the direction of the change of q. Their errors equal ell_i. Common quantile coupling gives endpoint disagreement |q_0−q_L|. The largest endpoint disagreement attainable by nested moves is min(V,q_0+q_L,2−q_0−q_L). To verify it, let D_j=sum_{i<=j}(q_{i-1}−q_i)_+. Minimize old mass a_j=|A_0∩A_j|: an expansion adds outside A_0 first, a contraction deletes inside A_0 first. The exact recursion is a_j=max(a_{j-1},q_j+q_0−1) on expansion, a_j=max(0,a_{j-1}−(q_{j-1}−q_j)) on contraction. Induction gives a_j=max(0,q_j+q_0−1,q_0−D_j). Since V=q_L−q_0+2D_L, the asserted endpoint maximum follows. Mix the two nested constructions to achieve any intermediate endpoint disagreement, preserving each local minimum. This includes all feasible T<=V.

For T>V, fix endpoint sets A_0,A_L with disagreement T and correct measures. Keep their intersection unchanged, remove only points from A_0 minus A_L and add only points from A_L minus A_0, monotonically across the path. For edge i, remove (q_{i-1}−q_i)_+ and add (q_i−q_{i-1})_+, and at one minimum-weight edge add an extra (T−V)/2 to both removal and addition. These are nonnegative amounts. Their totals are respectively (q_0−q_L+T)/2 and (q_L−q_0+T)/2, exactly the available endpoint difference masses, so all steps can be performed. Marginals are preserved, and the extra disagreement T−V is paid only at the cheapest edge. This reaches the bound. The joint distribution of two binary endpoints is specified uniquely by their marginals and t, so these path laws can be glued at the actual endpoints rather than merely match their individual marginals.

## Multi-path theorem

Suppose k paths share just their two endpoints (parallel edges allowed). On each path i compute C_i, V_i, w_i* and parity sigma_i as above. The exact minimum over joint laws of all vertices is

    sum C_i + min_{t in endpoint Fréchet interval}
       sum_i w_i* [T_i(t)−V_i]_+,
    T_i(t)=t if sigma_i=0, otherwise 1−t.

The lower bound is the path theorem, and the upper bound follows by conditionally independent internal couplings given the actual TWO endpoint bits. Thus all the nonlocal obstruction is a single named shared endpoint disagreement. It is a convex piecewise linear problem: evaluate just interval endpoints and the breakpoints V_i or 1−V_i in the interval. This works for unequal probabilities, weights, arbitrary path lengths and mixed signs. For equal p=1/2 throughout, C_i=V_i=0; the answer is min(sum even-path w_i*,sum odd-path w_i*). This recovers exact signed frustration on a multi-path core.

## Signed cycle and cactus corollaries

For a signed cycle put ell_e equal to the Fréchet minimum error on each edge, C=sum w_e ell_e, V=sum ell_e, w*=min w_e. If its desired parity XOR is zero, a global gauge and shared quantile attain C. Otherwise

    optimum = C + w* max(0,1−V).

Each actual error word on an odd-signed cycle has odd parity, so expected total error is >=1. This is the lower bound. For achievability gauge every edge except a cheapest edge to agreement, apply the nested path construction on the rest, and maximize endpoint disagreement (desired opposite on the omitted edge). The path has total variation V−ell_*, and its endpoint max disagreement without the nesting constraint is 1−ell_*. Nested coupling achieves their minimum, so the omitted edge error is max(ell_*,1−(V−ell_*)). Exactly the stated total budget follows. Thus the necessary extra is paid at a SINGLE cheapest seam; not a separate tariff on every cycle edge.

For a signed cactus, every cycle gets this independent exact charge, and bridges get local Fréchet minima. Glue the chosen block couplings along the block-cut tree by conditioning on the actual articulation bit, preserving all marginals (for a zero-probability conditioning event choose its conditional law arbitrarily). On theta graphs, the two cycle equations share endpoint state and independent block bills are in general wrong; the multi-path formula supplies the missing joint state.

## Finite replay and typed archived connections

A three-atom probability space gives a finite exact check for p_i in {0,1/3,2/3,1}. Enumerate all sets of three atoms of each allowed size, and all paths on two through five vertices with cyclic weights 1,2,3. Compare every attainable endpoint disagreement and exact minimum to the path formula. All 1,700 comparisons agree. For the three length-two paths of K2,3, 2,000 deterministic pseudorandom choices of these marginals, six signs, and weights 1..4 were checked by all legal atom-set assignments against the one-dimensional minimization. All agree. Proof above holds for real data, independent of tests.

- [Diamond boundary and transport energy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/diamond-independent-front-spring-and-interior-resistors.md): separates coarse boundary penalty and internal transport. Here the exact path cost separates C and a least-weight hinge in the retained endpoint disagreement.
- [Tetrahedral overlap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-jet-tetrahedral-face-obstruction.md): proper faces can individually pass while no common lift exists. Multi-path theorem does not discard the endpoint joint law; all branches have to use the SAME t. Binary case has exact piecewise linear gluing tariff, not a global arithmetic theorem.
- [Quartic carry chamber parity seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/carry-chamber-short-tail-quartic-parity-seam.md): signs around the cycle accumulate by XOR, but the magnitude of the closure bill is the named sum of ell values and the cheapest physical edge. This suggests retaining magnitude with the parity, not claiming a Gilbreath bound.

The peer cactus coupling theorem treated categorical marginal distributions; this binary signed theorem is complementary. The recent theta Walsh enumerators retain parity sector via two-ended path transfer, and here an exact endpoint-pair coupling is the corresponding probabilistic resource. No improvement to source's 0.1202 constant or general Collatz/absolute shtuka claimed.
