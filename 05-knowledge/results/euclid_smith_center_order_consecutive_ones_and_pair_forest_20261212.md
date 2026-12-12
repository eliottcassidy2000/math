# Shared Smith-height orders: a consecutive-ones test and an exact pair regime

The [common height hardness result](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1) concerns minimizing the excess. Deciding if the excess is **zero** is instead a consecutive-ones problem, even with arbitrarily many primes and depths. An exact weighted optimizer is also available in the separate case where the positive pair overlaps have maximum degree two. This complements the two-prime depth-one caterpillar criteria, and is a finite residue-tree result, not a claim about CRT existence or absolute shtukas.

## Zero excess: one incidence matrix

Columns are marked labels. For every occupied residue-tree edge at every prime, put a row indicating its descendant marks, dropping duplicate rows. Distinct nonempty descendant sets at a prime form a laminar family with at most 2k−1 distinct sets on k marks (so long unary tails do not increase the row count). In a common order all local edge-run terms vanish exactly when each row is consecutive. The terminal label must additionally be deepest at every prime; form the candidate intersection T. For each v in T, append the row of all labels except v and run the classical [Booth–Lueker consecutive-ones test](https://www.sciencedirect.com/science/article/pii/S0022000076800451). This extra row forces v to one end, and reversal puts it at the last end without changing the other constraints. Conversely every simultaneous minimizer passes its own test. Thus an ordered zero-excess witness or a negative decision takes polynomial time in the compressed incidence data, with at most k tests. In particular general hardness of optimal positive excess does not imply hardness of testing simultaneous attainment.

## Weighted path savings and the degree-two case

For label i let D_i=∑_p d_(p,i) log p. For two labels let L_ij=∑_p depth(LCA_p(i,j)) log p. Any universal prefix may be subtracted at each prime: it contributes constants independent of label and order. The total log height on an order σ is exactly
```
2 ∑ D_i − D_(σ_last) − 2∑ L_(σ_i,σ_(i+1)).
```
So for a specified terminal v maximize the total overlap weight of a linear forest of positive edges, with degree at v at most one. Every order provides such a forest by retaining its positive adjacencies. Conversely orient and concatenate the paths of a feasible forest, ending with the path containing v oriented toward v. This realizes at least its weight; any bonuses from the connecting edges can only help. Thus the optimal scores agree. Then optimize with the endpoint bonus D_v over v.

Now suppose the positive-overlap graph has degree at most two, for example if there are two primes and each shared nonuniversal prefix at each prime sits on at most two marks. The graph consists of weighted paths and cycles, after adding weights when the same pair occurs twice. A path component loses no edge unless the terminal is internal, in which case remove the cheapest of its two incident edges. A cycle not containing the terminal loses its cheapest edge; a cycle containing it loses the cheaper incident edge. Exactness follows because these deletions are necessary separately and sufficient. This gives the optimum height even when no order attains both local minima. The same formulas hold with every tree level weighted by a nonnegative value rather than log p. The maximum-degree-two hypothesis is on the *overlap graph*, not the CRT incidence graph and not on each prime's number of marked rows.

For a prescribed terminal the full overlap graph admits a simple relaxation: a maximum weighted degree-two subgraph with degree ≤1 at the terminal. It differs from a linear forest only by cycles. If the positive overlap graph has girth g, deleting the cheapest edge of each cycle retains at least 1−1/g of the possible edge savings. In the forest case there is no rounding loss. This is an approximation to savings, not a multiplicative approximation to the height.

The degree-two rule was compared with exhaustive permutations on 120 seeded unions of weighted matchings of sizes 2 through 7, with every terminal tested (540 exact comparisons).
