# Exact adaptive one-lie edge cost for every support size

[Hadamard closes the full-support case](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4); [Euler's K5 replay](https://github.com/eliottcassidy2000/abstract-structures/commit/4d101f2546b31f8c212254c1948220bf5686e2bb) shows why puncturing it changes the answer. Here is the exact general cost for physical (possibly repeated) edge reads with one adversarial lie.

Let a rank-one Tate ambiguity have support t≥1 in ambient rank g, and let h=g−t, k=t−1. The code is a complete physical cut code on t vertices and h independent outside bits. For every nontrivial instance, the adaptive worst-case query cost is
```
M = k + 2h + u,   where u is the least integer ≥1 with
k ≤ 2^(h+u) − 2^(h+1) − u + 1.
```
If t=1,h=0 there is nothing to read. With e erasures allowed in addition to the one lie, add exactly e for the nontrivial instances.

## Upper bound: spend the saved outside confirmations only on lie branches

Read a spanning path inside the support (k queries) and every outside singleton once (h queries). Now partition the k path edges in order into at most u−1 blocks, assigning the j-th block capacity 2^(h+u−j)−1. The sum of these capacities is exactly 2^(h+u)−2^(h+1)−u+1. Their tests use one physical chord each and compare its answer with the XOR of the initial path answers in that block. Empty blocks need not be queried.

At the first discrepancy, the lie is spent: it was either at a path edge of this block or at its chord. Locate it by interval-prefix checks, which are physical edges of the complete support graph, with at most h+u−j remaining queries. All outside answers are then already correct. If the checks all pass, the inside word is correct, and there is no corrupted inside query. Confirm the h outside bits one at a time; if the answers disagree, read that bit once more and trust the other original bits. This costs at most h+1 after the u−1 block checks (no such queries if h=0). The total is at most M.

## Lower bound: a shorter clean branch and an asymmetric sphere

On a truthful history identifying a unique word, every outside bit has been queried at least twice: one read can be mimicked by the word with only that outside bit flipped and one lie. At least k inside queries are needed because the measured edges must connect the support. Moreover, a truthful history can always be terminated *before* the last allowed query: at a node with one query remaining, if a no-lie candidate still exists, it can give either final answer. Any other feasible candidate can give at least one answer and would then be confused with it. Hence at that node the truthful candidate was already uniquely determined. Prune every such node. In a budget-M successful tree every zero-lie path now has length at most M−1.

Fix all outside bits arbitrarily and answer every outside query truthfully, deleting those vertices in the resulting decision tree. Each internal truthful leaf then has depth L≤A=M−1−2h, while a leaf with an inside lie has depth ≤B=M−h: every outside bit must still be read once, since an unqueried outside bit could never be distinguished, even on that transcript. For each of the 2^k inside words one obtains its clean transcript and L distinct one-lie transcripts by placing the lie at one of the L clean-path internal queries. Their terminal leaves are distinct from every other word's leaves. Kraft therefore gives
```
1 ≥ 2^k (2^(−A)+ A·2^(−B)),
```
because 2^(−L)+L·2^(−B) is nonincreasing for L≤A≤B. Substituting M=k+2h+u yields exactly the claimed inequality. Erasures can be retried, and placing all e at the very start forces e extra attempts.

On K5 this gives 9,9,8,7,7 for t=1,…,5, matching the exact replay. For h=0 it reduces to the ordinary binary sphere bound. For t≥2 and t≤2^(h+1)−1, it reduces to u=2. The result uses the ability to query any physical edge on the support and never uses a parity of several disjoint edges as one query.

## Archive transfers

- [Recovered renewable Chan–Pak interval banks](https://github.com/eliottcassidy2000/math/commit/9359d1d61003501d706a8cbd8e1af9a05ea2cd60): align receiver resources rather than marrying isolated outputs.
- [Fibonacci leaper flights and the knight weave](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77): the legal moves preserve the route rather than allowing arbitrary parity subsets.
- [Chebyshev composition and the remaining phase-cancellation locus](https://github.com/eliottcassidy2000/math/commit/3f701606d4f865850a6970561eeab1738a450d30): separate the detection event from the residual cancellation state. These are transfers of proof ideas only.

The theorem prices a finite local ambiguity code, not a global arithmetic height or an open Erdős problem.
