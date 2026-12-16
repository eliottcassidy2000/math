# Binary prefix recovery with t lies has exact adaptive cost d+2t

This extends the [one-lie adaptive theorem](https://github.com/eliottcassidy2000/math/blob/8c10326be6b8025ce182f2b17222adf5068dc3e0/research/binary-prefix-one-lie-sharp-adaptive-budget.md), the [flat-root unequal-token law](https://github.com/eliottcassidy2000/math/blob/783c6879e22cc223af7d1c0012f51f925ba58f37/research/projective-depth-one-unequal-adaptive-lie-budget.md), and the [fixed noisy prefix budget](https://github.com/eliottcassidy2000/math/blob/fa345afa5799c2d46b175b73fe52ed610906ceff/research/projective-prefix-oracles-sharp-fixed-noisy-read-budget.md). A query names a leaf and its honest answer is the depth of the common prefix with the unknown leaf. Allow t arbitrary lies, no erasures, and no physical rereads.

**Exact costs at depth d≥1:**

    all nodes binary:                   d+2t
    three children at root, binary below: d+3t+1.

For d≥2 it suffices that the two leaves in each deepest sibling pair have together at least 2t+1 physically distinct probes. This condition is also necessary for identifiability, even with feedback. For d=1 at the ternary root, assume t+1 copies per leaf; the flat-root theorem already gives the displayed cost. Equal copies ≥t+1 per logical leaf suffice for all cases.

## Pool sibling probes without losing any answer

In a binary deepest sibling pair, querying the mate has the same common-prefix answer except that the last two depths d−1 and d are interchanged. Thus physically distinct probes at either sibling implement either logical query, after that deterministic interchange. If the total inventory on a pair is ≤2t, its two targets cannot be distinguished: answer equally on all other probes, and split the distinct honest answers on these at most 2t probes to stay within t discrepancies of each target. This argument also works against an adaptive strategy.

## Stack decoder for the binary tree

Each reply to a leaf probe names a single prefix cylinder: the opposite next bit after the stated common prefix, or the full leaf on the last value. Maintain a stack of compatible nested cylinders, beginning with an empty stack representing the root. Probe any leaf under the top cylinder. A compatible reply pushes a strict refinement (or one more singleton copy at a leaf). If the reply is incompatible, discard it and pop the top entry. Those two answers point to disjoint cylinders, so at least one was a lie. Let c be the number of these disjoint discarded pairs. Stop when the stack ends in more than t−c copies of one singleton: at least one of those replies was honest.

There are at most d−1 nonsingleton entries and at most t−c+1 singleton entries at termination. Every discarded pair accounts for exactly two probes, hence the total is at most

    d−1 + (t−c+1) + 2c = d+t+c ≤ d+2t.

There is room for the next physical probe whenever the decoder has not stopped. Before querying a nonleaf prefix, take any deepest sibling pair inside it. No retained answer queried in that pair can contain that whole prefix: an answer from the pair either excludes both siblings or names a singleton. At most 2c of its copies have then been used. If at a singleton, its sibling pair can additionally have been used by retained singleton entries, at most t−c before stopping. Thus at most 2t copies are occupied in the relevant pair in either case, leaving a fresh probe. An out-of-alphabet report, if allowed, is a visibly known lie and can simply be discarded, consuming one read and one lie slot.

For the lower bound, an honest adversary spends d−1 queries choosing the other binary child one level at a time. Probes outside the currently retained subtree do not help. The two deepest siblings then remain possible with all t lies unused. Their distinguishing probes need at least 2t+1 comparisons, since 2t replies can be split within t errors of either target. This gives d+2t.

## Ternary root

At depth d≥2 choose one logical leaf u and poll its exact reply via the probes pooled from its binary sibling pair until one reply has appeared t+1 times. This uses t+1+b probes if b replies differed from the certified value; all b were lies. The root-zero reply leaves the two untouched other branches, a binary tree of depth d. A positive reply either identifies the target or leaves a smaller binary subtree disjoint from the polled sibling pair. In both cases the remaining tree has unused inventories and the binary decoder needs at most d+2(t−b) more probes. Thus total cost is at most d+3t+1−b. At depth one the leaf-token argument gives 3(t+1)−1, the same formula.

For the matching bound at d≥2, answer zero at the root as long as possible. If a root branch i has been queried n_i times, all leaves in that branch remain indistinguishable on this transcript, with t−n_i lies remaining if n_i≤t. A branch is eliminated precisely on its (t+1)-st such probe. The algorithm cannot conclude until at least two branches have been eliminated. Just after the second elimination, the surviving branch has been queried u≤t times, so the prefix already cost at least 2(t+1)+u. Its entire binary subtree of depth d−1 remains possible with t−u lies, requiring at least (d−1)+2(t−u) further probes by the binary lower bound even if inventories are unlimited. The total is at least d+4t+1−u≥d+3t+1.

For rank-two binary Witt localization, the logical depth is the Smith gap d. If L is physical precision, the sibling inventory is 2·2^(L−d). Hence the adaptive theorem applies whenever 2^(L−d)≥t+1, and no scheme is possible below that inventory. It prices discovery of the named direction, not a height or gluing theorem.

Archive draws: [the hidden merger-scale challenge](https://github.com/eliottcassidy2000/math/blob/3782cfa1eb76d2c8cc2f38228ed24b3fefa15b0f/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md) motivates separating physical query copies from logical reads; [the sparse Rule 30 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) distinguishes a direct cross-boundary read from extending a one-wing transcript; [guarded Zeckendorf allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggests a stack rather than charging a failed address twice at each downstream scale.
