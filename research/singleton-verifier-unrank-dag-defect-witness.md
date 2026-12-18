# Directly unrank one-extra-read covers on an arbitrary addition DAG

The [last-slack rule](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) gives a one-extra-read cover at every level of a complemented two-copy addition bank. Its forward walk can be exponentially long. A [direct Fibonacci compiler](https://github.com/eliottcassidy2000/math/blob/172a7e49dc54e2e27aefce733ede1620dc0445c3/research/heraclitus-alternating-fibonacci-greedy-defect-and-parity-onset.md) avoids this for its one-copy chain. The two-copy rule can also be evaluated directly, on **any** finite addition DAG, including the [shared multi-generator bank](https://github.com/eliottcassidy2000/math/blob/8eef3f189d39a60995017de61c38541b431a5e4a/research/singleton-verifier-shared-binary-multi-generator-exact-cost.md). In adjacency-list order the algorithm uses O(V+E) arithmetic operations, independent of the requested remainder or the normalizer's magnitude.

## The event sequence is an unfolded preorder

Number the vertices in increasing topological order. Fix one named free root r. Begin with x_r=1, y_r=0, all other slots zero; the different free roots remain zero. A nonroot vertex v is slack when the sum of its X-side parents exceeds y_v. A step increments x_v,y_v at the largest slack v. Its own slack disappears; its children, which are all later than v, had no slack and now have one. This matches a preorder traversal of the tree of all directed paths out of r, with each child list visited in **decreasing** topological order. The initial vertex r is the first visit, not a Y-side increment.

To see the ordering even when paths merge, consider the current maximum slack vertex v. All other pending events have smaller index, and every descendant of v has larger index. Hence processing the whole subtree rooted at this visit to v cannot interleave with any older pending event. Within that subtree the same comparison recurses. Multiple visits to a DAG vertex correspond to different paths, not multiple simultaneous units of slack. This also explains why changing the pending-event order is not harmless.

## Skip entire subtrees, propagate their counts once

Compute the unfolded subtree lengths backwards on the DAG:
```
L(v) = 1 + Σ_(v→w) L(w).
```
At root r the length L(r) equals its exact-level generator q_r: the multiplicity of each named slot is the number of directed paths from r to that slot, including the empty path. Write k=q_r h+s with 0≤s<q_r. Take the first s+1 visits of the unfolded preorder. The following traversal never explicitly unfolds the tree.

1. At the current node record its visit in a vector A and subtract one from the remaining prefix length.
2. Scan its children in decreasing order. If a child's subtree fits, decrement the prefix by its L(w) and add a marker at w in a second vector M. If the next subtree does not fit, descend into it. Stop when the prefix is exhausted.
3. Propagate M forward along the original DAG: for each edge v→w add M_v to M_w in topological order. At the end M_v is the number of appearances at v contributed by all skipped complete subtrees. The vector of prefix visits is A+M.

At most one child is entered partially at each step, so the explicit traversal is a single increasing path and all adjacency scans together cost O(E). The final propagation is also O(V+E). To output the cover, add h copies of the exact r-generator cover to both chambers; for the residual part take x=A+M and y=A+M−e_r. This is a valid cover of cost 2k+1. It is optimal whenever k is a gap, but for a general multi-root bank the algorithm does **not** decide if k is representable in the other generators. Integer magnitudes and sorting costs are separate from the stated arithmetic-operation bound; sorted child lists can be built by visiting vertices in decreasing topological order and appending each child to its parents' lists.

The direct traversal and the actual slack walk agreed for 3,935 root/remainder instances on seeded generated DAGs. The structural reuse is the [rooted size-change register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md): fully outside the cut one may propagate aggregate counts, but along the cut one must keep which child was entered. This is about an abstract repeatable singleton bank. It does not produce physical Rule 30 phase probes and is not a polynomial-time exact-level membership algorithm.
