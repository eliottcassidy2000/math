# Exact marked readouts of one forest-grammar ledger

The [repeated-forest integer ledger](https://github.com/eliottcassidy2000/math/blob/e6329a910cdd70c0bcd3729e2a034da55dcdf08f/research/erdos600_exact_score_repeated_forest_grammar_fixed_parameter_20261214.md) certifies that some labeling has a specified score and balance. Here the ledger is fixed, and the question is what a **uniform labeling of that one ledger** does at named vertices. With d rooted types and q named occurrences, the complete joint sign law can be computed and sampled exactly in 3^O(q)·poly(input bit length), without expanding the forest. The count of the entire ledger also has an explicit factorial product. This is neither an exact count over all ledgers at a score nor an unrestricted Erdős #600 result.

## The correct uniform measure

A type i has R_i roots, and each occurrence has m_ij children of type j, with children later in the type order. Use the existing ledger variables r_i(a) for roots in sign a, x_i(a) for all type-i occurrences in sign a, and y_ij(a,b) for type-j children in sign b of type-i parents in sign a. Treat occurrences as named by their root index and sequence of child-slot indices. A feasible ledger assigns every occurrence once, and the number of labelings realizing it is
[
\prod_i \frac{R_i!}{\prod_a r_i(a)!}
\prod_{i,a,j}
\frac{(m_{ij}x_i(a))!}{\prod_b y_{ij}(a,b)!}.
]
At a root type, choose a multiset permutation with the specified r counts. At each parent type and sign, choose a multiset permutation separately over its child slots of each later type j. The ledger fixes the number of slots in each pool independently of which parents received each sign. Thus the displayed product does not depend on any earlier choices. Independent uniform allocations at these successive stages generate the uniform law on the ledger fiber, not merely an exchangeable approximation. The factorial product can be stored directly even when its value has exponentially many bits.

For q marked slots of one pool of size M with sign counts c_b, if a particular sign assignment requests k_b slots of each sign, its probability is
[
\frac{\prod_b (c_b)_{\underline{k_b}}}{(M)_{\underline{\sum_b k_b}}},
]
with probability zero when any request exceeds its count. This is the ordered [sampling-without-replacement law](https://era.ed.ac.uk/items/804c08e7-927c-44c0-8bb5-14c6ab548f46). The same formula applies to root pools.

## Keep the marked ancestor frontier, not the full forest

Read the root-to-occurrence addresses of the q queries, identify coincident prefixes, and form their ancestor union. Its size is at most qd: types strictly increase along a path. Initiate its named roots with the root-pool laws. Process the ancestor union in type order. At type i, the signs of its named parents are already in the current state. Group their *named* outgoing child slots by (i,a,j), and evaluate the joint probability of each allocation by the falling-factorial law. Forget the processed parent signs once their child signs have entered the frontier; enforce each requested observed sign when it is first assigned. Each frontier is an antichain in the marked union and meets at most q paths, so there are at most 3^q states. A batch transition has at most 3^O(q) choices. For the full joint law, retain the already observed signs too, or repeat over their at most 3^q assignments.

Specifying only the queried slots does not condition the law on any unobserved parent identity. At each stage, conditional on the full earlier labeling, the named slots are distinct and the permutation on a pool is uniform with fixed counts. Its probability formula depends on that earlier labeling only through the retained signs. This is why pooling over other parent outcomes does not change the transition.

Exact arithmetic is also compact: every used denominator for a pool divides (M)_(min(q,M)), and each pool is used in only one stage. A common denominator for the entire calculation is therefore the product of these short falling factorials over all root and transition pools. Its bit length is polynomial in the binary ledger length and q. The exact output can be sampled with a uniform integer from a common denominator, using rejection of out-of-range random bit strings.

## A two-mark failure of the independent-edge shortcut

If two roots carry the same sign and each has one child, with the sole child pool prescribing one plus and one minus, each child is fair but they are always opposite. More generally in a single balanced plus/minus pool of size M, two distinct slots have sign covariance −1/(M−1), even when they are at unrelated parents. The shared pool is the surviving mark, not just the local rooted tree.

An integer replay grouped all 59,049 ternary assignments of a ten-vertex grammar with a type appearing both at roots and under distinct parent types. The literal enumeration gave 19,818 ledger fibers. For 181 sampled fibers, the computed law on four named occurrences agreed exactly at every sign vector, using common-denominator integer cross-multiplication. The proof applies to all feasible ledgers, including exponentially larger root and child multiplicities.

The [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) distinguishes a label needed for later continuation from an unmarked aggregate. The forest calculation makes that distinction quantitative: pool counts alone produce a compact witness, but a joint query must retain each slot's ancestor state until its pool is read. It is separate from [whole-score counts modulo prime powers](https://github.com/eliottcassidy2000/math/blob/5543c9b6dd87771d473f8cecd279bcdb617eae20/research/erdos600_repeated_forest_prime_power_score_counts_20261214.md), which sum over multiple ledgers with additional arithmetic structure.
