# Exact adaptive lie budgets on level-regular prefix trees

This extends the [binary cancellation stack](https://github.com/eliottcassidy2000/math/blob/08d2440f1ba962b8816fe0fbab7edcecc4af6157/research/binary-prefix-arbitrary-lies-exact-adaptive-stack-budget.md) to **every** residue branching factor. The proof needs more than cancelling a disjoint pair: at a nonbinary node one contradiction can be witnessed jointly by all the previously rejected children.

Let a tree have depth d and b_j≥2 children at every vertex of level j−1. A probe names a leaf and reports its common-prefix depth with the unknown target. Allow t lies and s flagged erasures; no physical probe may be reused. Put

    B=Σ_(j=1)^d (b_j−1),    b=max_j b_j.

With **at least 2t+s+1 distinct physical probes per logical leaf**, the sharp adaptive worst-case read count is

    B + b t + s.

For projective rank-two Witt localization over residue field F_q this becomes

    1 + d(q−1) + (q+1)t + s,

where d is the Smith-exponent gap. Thus the constant multiplying lies is the largest local fan-out, not a sum over depths. The stated physical supply is sufficient; it is not claimed minimal for nonbinary trees. The [earlier binary sibling pooling](https://github.com/eliottcassidy2000/math/blob/cc9d904745888477b2fda4e643359dbff51e851d/research/binary-prefix-joint-adaptive-lies-erasures-budget.md) can need fewer copies.

## A small witness whenever a new reply contradicts the retained bank

A nonterminal reply represents the cylinder below one prefix vertex V with the queried child of V deleted. A terminal reply is a singleton. Keep a family of compatible replies, not necessarily consecutive, and let S be their intersection. Probe any leaf of S. If a valid reply intersects S, retain it. If it contradicts S, discard the new reply together with a witness of at most b−1 old replies that already contradict it. Count this as one cancellation group. Groups use disjoint observations, so each certifies at least one spent lie.

The witness bound is exact in its structure. A retained singleton serves alone whenever present. Otherwise the prefix vertices of all retained replies lie on one ancestor chain, because their regions share S. If V is the deepest such vertex, the intersection is the union of its still-allowed child subtrees: all strict ancestors include V fully, and the replies at V delete named children. For a new reply with prefix vertex W strictly above V, or disjoint from it, incompatibility is witnessed by one reply at V. If W is strictly below V, incompatibility requires its first child below V to have already been deleted, again witnessed by one reply. If W=V and incompatibility occurs, the newly deleted child is the only still-allowed child, and one earlier reply for each of the other children suffices. A new singleton outside S is excluded by some single old reply. Invalid reply symbols prove a lie alone.

No cancellation group uses a given logical leaf more than twice. In the multiple-witness case the old probes lie in their different deleted children, and the new probe is in the sole allowed child. In a single-witness group there are at most two probes total.

## Counting progress without charging one more read at the bottom

Let c count the cancelled groups. At most t−c lies remain in the retained records. Once the current intersection is a singleton x, stop as soon as every other leaf contradicts at least t−c+1 of the retained records. The cancellation groups then supply the missing c contradictions for every competing target.

The nonsingleton records currently retained are all before the first retained singleton record, if any: once a singleton record is retained, subsequent compatible queries of that point must also return its singleton. Their compatible replay therefore starts at the root and advances the usual noiseless potential. Explicitly, if the current intersection is the union of a≥2 allowed children of a level-j vertex, its remaining potential is (a−1)+Σ_{i>j+1}(b_i−1). A single allowed child is promoted to its full child subtree; a leaf has potential zero. Every compatible probe from a nonsingleton intersection strictly lowers this potential by at least one. This remains true for the subsequence of retained records: deleting other past records enlarges, never shrinks, the permitted set at each replayed query.

If the nonsingleton records already determine x, there are at most B of them, and just t−c singleton confirmations suffice: every rival already contradicts some nonsingleton record. Otherwise there are at most B−1 nonsingleton records (remaining potential ≥1), and t−c+1 confirmations suffice. Thus at stopping the number of retained replies is at most B+t−c; immediately before stopping it is strictly smaller. Including at most bc cancelled replies and s erasures, we obtain B+t+(b−1)c+s≤B+bt+s. Before a stop, any queried leaf inside the current intersection has been used at most 2c times in cancelled groups, at most t−c in retained singleton replies, and at most s in erasures. No retained nonsingleton reply queried at that leaf is possible, since such a reply would exclude it. Hence the claimed physical supply always leaves a fresh probe.

## Matching lower bound

Spend all s erasures upfront. Now choose a level with b_j=b. On all earlier levels adversarial honest replies remove one tested child at a time, giving the corresponding Σ(b_i−1) comparisons while preserving all t lies for the remaining regular subtree. Probes outside it provide no information and only increase the count.

At the selected level answer with the current prefix depth until all but one of its b root children have been excluded. When a child has been probed n_i times, every leaf in it remains feasible, with t−n_i lies, unless n_i>t. Thus no strategy can conclude before excluding b−1 children, and the adversary can sustain this reply up to that time. If the final child's count is u≤t, the probes at this level cost at least (b−1)(t+1)+u. When there is a suffix, its noiseless budget is B_suffix; by forcing honest descent to its bottom flat root and then applying the unequal-token theorem, the suffix costs at least B_suffix+(t−u), because its last branching factor is at least two. This already gives B+bt+s. If the selected level is the last level, use the flat-root theorem directly instead of eliminating first. All these bounds permit unlimited query inventories, so they also apply to physical nonreread observers.

The largest fan-out prices a discarded compatibility cluster, while the sum of fan-outs minus one prices genuine depth. This is a query theorem, not a new correspondence or height estimate for an absolute shtuka.
