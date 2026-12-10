# Carmichael’s read-two cost problem: signed cuts and a real triangle obstruction

The [first-cost-gap reformulation](carmichael_totient_first_cost_gap_20261210.md) asks for the two cheapest distinct odd preimages on each nonempty odd ray. The [static treewidth obstruction](carmichael_totient_candidate_treewidth_20261210.md) is about all allowed candidates. Here we work instead with a residual instance after fixing or branching on candidate choices. When at most two variable choices touch each odd-prime row, there is an exact signed-cut criterion for finding both cheapest supports. Low row incidence alone is not enough: it permits an arithmetic odd-cycle obstruction even when the visible positive clauses form a path.

## From odd valuation balances to binary relations

Fix the odd target u and cost cap K. Use a Boolean selection x_q for each prime q=1+2^j d with j≤K and d|u. Its cost is j. The odd-prime row p has budget b_p=v_p(u), receives debit v_p(d(q))x_q from each q, and can absorb any residual 0,…,b_p only if x_p=1. This is the [exact candidate-component ledger](carmichael_totient_odd_component_reduction_20261210.md): a selected absorber p takes exponent 1 plus residual. Subtract all fixed debits, while distinguishing a fixed-selected, fixed-absent, or variable absorber. A negative budget rejects the branch. A zero budget forces all remaining positive debits off and leaves its absorber unrestricted.

For positive residual budget B, suppose that each row sees at most two free variables, including its own absorber if free.

* If its absorber is absent, the row is an exact weighted sum of up to two Boolean debits. It is impossible, unit-forced, or an XOR of two equal debits with B equal to one of them.
* If its absorber is already selected, the row is an upper bound. After individual over-budget debits are forced off, the only nontrivial binary relation forbids two simultaneous debits whose sum exceeds B.
* If the absorber x is free and there is one debit y of size a, then a>B forces y=0 and x=1; a<B forces x=1; and a=B gives exactly x∨y. If there is no variable debit, x must be 1.

This also covers smaller supports, fixed choices and propagation. Reject contradictions. Merge each XOR-connected component as a signed variable, so that every original variable is determined by a component phase or a forced constant. Substitute in every remaining clause; a clause whose endpoints merge is a tautology or unary, which can be simplified. Each nontrivial surviving binary clause forbids one pattern (a,b) on distinct component variables i and j.

## When a cut gives both cheapest supports

Choose switch bits g_i, one per component. In switched coordinates, the forbidden pair on edge ij becomes (a⊕g_i,b⊕g_j). We need this to be an opposite pair, so that the clause is an implication. The necessary and sufficient switching equations are

    g_i ⊕ g_j = 1 ⊕ a ⊕ b.

They are solvable exactly when the prescribed parities sum to zero around every cycle, including cycles from parallel edges; propagate them along a spanning forest and check the remaining edges. In that sector every remaining clause gives an implication, and the objective, after substitutions and switches, is an affine sum of unary costs.

Use a directed minimum cut: Boolean 1 means the source side, and the implication y_i≤y_j is an arc i→j of capacity exceeding the sum of all absolute finite costs. For a cost c_i y_i with c_i≥0 use i→sink of capacity c_i; for c_i<0 use source→i of capacity −c_i and add c_i to the objective constant. Fixed values are also enforced by heavy arcs. A cut hitting a heavy arc when all feasible cuts would cost less certifies infeasibility. Otherwise it returns the exact cheapest feasible support in the branch. The second distinct support can be found by one more cut per surviving variable, each time forcing that variable away from its first optimum, then taking the cheapest of those results. Any distinct support differs in at least one such variable. The two costs may tie; discard any answer above K. This is polynomial in the number of listed candidates and incidence relations; it does not assert that enumerating candidates or reaching a read-two branch is polynomial in the bit length of u.

In the special case where all nontrivial rows have a free absorber and just one exact debit, the positive-clause graph before merging is a forest: direct the edge from the absorber p to the unique debit q, with p<q and outdegree at most one. A smallest vertex on an undirected cycle would have two outgoing edges. However, once absent-absorber XOR rows are allowed, the path argument does not survive the merge.

## Exact arithmetic obstructions, not just arbitrary Boolean examples

Use odd targets of the form u=7·11·A·B·C and consider a conditioned branch allowing only five prime labels A,B,C,D,R. In both examples below the predecessors have the prescribed shapes: A−1 is a power of 2 times 7; B−1 a power of 2 times A; C−1 a power of 2 times B; D−1 a power of 2 times 11C; R−1 a power of 2 times 77. Trial division verifies primality. The odd-prime rows give, with lower-case Boolean labels,

    a+r=1,   d+r=1,   a∨b,   b∨c,   c∨d.

All rows see two choices. The positive clauses form a path, yet merging the XORs gives a=d and r=1−a, leaving a triangle of positive clauses. The three edges all require opposite switch bits, impossible. This triangle is not removed by unary propagation.

* Take (A,B,C,D,R)=(29,59,1889,83117,617), with costs (2,1,5,2,3). The objective after merging is 3+a+b+5c. The four allowed support costs are 5,9,9,10. So a residual read-two branch can have a unique minimum and no support even three levels above it. On the **unrestricted** ray u=248870083 the minimum cost is 4 with six distinct choices; this example is not a Carmichael counterexample.
* Take (A,B,C,D,R)=(29,233,467,82193,617), with costs (2,3,1,4,3). The objective becomes 3+3a+3b+c. The two cheapest integer supports cost 7, while the ordinary row-inequality relaxation has optimum 13/2: a=b=c=1/2 attains it, and combining the edge constraints with weights 5/2,1/2,1/2 proves the matching lower bound. The **unrestricted** ray u=242974963 has unique cost 2 and two cost-3 supports; again there is no counterexample.

For replay of the unrestricted claims, the targets are squarefree. Enumerate their 32 divisors d, test each 1+2^j d by trial division with j≤5 in the first case and j≤3 in the second, and enumerate subsets with the same caps. Accept exactly when selected odd predecessor masks are pairwise disjoint and their union together with selected absorber labels covers all five bits. The counts through the first nonempty layers are as stated; the odd prime 3 is an optional empty-row cost-one choice on these unrestricted targets.

The [seminar’s read-k versus coloring distinction](https://app.slack.com/archives/C0CR5PHT4LR/p1796895191531269) prompted testing row incidence separately from the geometry after elimination. The next proof question is arithmetic: can the near-optimal residual sectors of a hypothetical smallest counterexample be forced either to satisfy the switching test or to expose a genuine one-unit move? The conditioned triangles show why a proof must use more than sparsity and the increasing predecessor order.
