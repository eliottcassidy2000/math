# First-tree one-error repair is priced by leaves, up to log diameter

In the [first-tree capacitated path-cover model](./dark-circle-one-error-arbitrary-first-tree-path-cover.md), let L be the number of leaves and D the diameter in tree edges. The extra read budget K after the fixed noisy tree, with no pair reread, satisfies

    ceil((L+3)/2) ≤ K ≤ ceil(L/2) + ceil(log₂(D+1)).

It also separately satisfies the usual transcript lower bound from the number of tree edges. Thus for broad trees the leading cost is one extra query per two leaves, with only a logarithmic dependence on the maximum tree-path length. In particular balanced binary trees of height h have excess above L/2 at most O(log h), rather than a term growing with their number of internal vertices.

**Lower bound.** On the all-clean branch, each tree path contains at most two leaf edges. Among K possible extra queries the last can cover no new edge and the penultimate at most one, by the exact capacity 2^(K−j)−1. Therefore at most 2(K−2)+1 leaf edges are covered, giving the bound.

**Upper bound.** List leaves in cyclic plane-tree order. Each tree edge cuts this list into two nonempty cyclic intervals. If L is odd, duplicate one leaf in consecutive slots so the list has even length 2q, q=ceil(L/2). Pair slots opposite each other, q apart. Every cut interval is crossed by at least one opposite pair: a proper contiguous interval of length at most q contains no opposite pair internally, and for a longer interval use its complement. The two slots for a duplicated leaf cannot be paired together on a tree with at least three leaves; the path case has two slots and no duplicate. The resulting q leaf-to-leaf paths cover every edge and each has length between 2 and D (the model has at least four labels). Use those q checks first, omitting any redundant check. With K=q+ceil(log₂(D+1)), even check q can introduce D new edges, and earlier checks can only have higher capacity. Thus the exact criterion supplies a valid adaptive repair.

For the star, D=2, these bounds agree when L is even; for the path the upper bound is 1+ceil(log₂(D+1)), which matches the transcript count when D+1 is a power of two. No generic placement or faults outside the specified one-error model are used.
