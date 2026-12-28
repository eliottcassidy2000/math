# A sharp ordinal guard for converse-folded tournament distance

Let delta(A,B) be minimum arc disagreement over bijections of the vertices of equal-order tournaments, and let delta_fold(A,B)=min(delta(A,B),delta(A,B^op)). Write T_r for a transitive r-vertex tournament and + for ordinal sum, with all cross arcs toward the later block. For every n>=3 the map

    A -> [A+T_r] modulo isomorphism and converse

is an isometric embedding of the unmerged n-site edit metric as soon as r>=n-3. For n>=4, every smaller nonnegative r fails even injectivity for some pair. Moreover the peer's particular five-site induced K3,3 survives with just one guard vertex, so the converse-folded single-flip graph is not a map graph at every order at least six.

## Why a three-site overlap is harmless

The [ordinal metric lemma](https://github.com/eliottcassidy2000/each-problem/commit/778593044ba4ca73a05e5002f9aa68a8b127b5af) gives delta(A+T_r,B+T_r)=delta(A,B). Its uncrossing proof also applies when the block sizes differ: an optimal bijection between ordered block lists has no inversion between distinct blocks on both sides. Indeed for an inverted source pair, the two source orientation indicators toward any third vertex are ordered, while the target indicators are ordered oppositely. Exchanging the images never worsens their combined mismatches and strictly improves the flipped pair.

Apply this to an optimum bijection comparing A+T_r to T_r+B^op, treating each transitive guard vertex as its own block. In the resulting alignment choose a common position order refining both block orders, which is possible because there is no inversion (sort positions by the ordered pair of their block indices). Hence A occupies the first n positions and B^op the last n positions. Their overlap has size k=max(0,n-r). Except within that common overlap, the cost is exactly the number of backward edges of A plus that of B^op, each counted outside the overlap in its induced order, because at most one of the two boards can be nontransitive on any such pair. Let those counts be b_A and b_B.

Reverse the order used for B^op to obtain a layout of B. Now the k marked common sites are the last k in A and also the last k in B. Compare these n-site layouts directly; outside the two suffixes the cost is at most b_A+b_B, since every mismatch needs a backward edge on at least one side. Relabel arbitrarily within the two suffixes without changing these upper bounds: all outside positions still precede the suffix. If k<=3, every k-site tournament is isomorphic to its converse. The best possible suffix mismatch between A and B is thus at most the actual overlap mismatch in the original opposite-guard comparison. Summing shows delta(A,B)<=delta(A+T_r,T_r+B^op). The converse fold cannot shorten the unmerged distance.

## Sharpness and the six-site obstruction

If r<=n-4, let k=n-r and take X=C3+T_(k-3), which is not self-converse because its cyclic strong component is first, rather than last. Then A=T_r+X and B=T_r+X^op are nonisomorphic, but their guarded boards T_r+X+T_r and T_r+X^op+T_r are converses. So no smaller common transitive guard can embed the entire metric.

For the particular five-site bank use the six masks 4,9,40 versus 5,8,41 in the peer's convention (lexicographic pairs, bit one is i→j). Append one sink to each. Comparing over all 6! bijections and against the converse gives within-shore distances 2 off the diagonal and all cross distances 1; all six folded classes remain distinct. The check needs only the six masks: for each pair compute its Hamming mismatch under every bijection, taking the minimum of d and binom(6,2)-d. At r=0 the masks 4 and 9 do collapse. At r>=2 the theorem above preserves the same obstruction, thus covering every order >=6. A triangle-free map graph must be planar, so this induced K3,3 excludes the map-graph property. No claim is made here about map representability at order five in the folded quotient.
