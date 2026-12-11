# Optimal rare-dimer rate for universal and deletion queries

The [support representation](riemann_rule30_time_bank_realizes_all_bipartite_dimer_graphs_20261211.md) permits arbitrary finite bipartite graphs, and [Euler's address compaction](https://app.slack.com/archives/C0CR5PHT4LR/p1797006095244129) bounds the programming length. The common *probability weight* is a different cost. It is exactly determined for a natural deletion deck.

Take L≥3 labeled left words. Require a universal right word U compatible with all L, and L distinct right words V_i each compatible with exactly the left words other than i. Among all realizations at arbitrary depth the largest possible weight of an edge from the universal word, or the largest equal weight on all present edges, is
```
2^(−L−1).
```
The count concerns conditional lag-two compatibility, not the Poisson intensity per physical site (which includes an additional factor 2^(−w)).

## Lower bound on the zero budget

The compatibility neighborhood of any right word is a face on the left Boolean cube. Its free coordinates are its zero positions before the last bit, and the always-free final bit. All L left words lie inside the universal face. For each i, the query V_i must fix some coordinate that agrees with all left words other than i and disagrees with i; otherwise it could not exclude i while retaining all others. This coordinate varies among the left words, so it is free in the universal face. It cannot be the final bit, since no right query ever fixes that one. When L≥3, one binary coordinate can isolate at most one left word in this fashion. Thus the universal word has at least L zeros before the last bit, and its compatible edge weight, 2^(−1−number of those zeros), is at most 2^(−L−1).

The same argument gives a local rate obstruction on any right vertex with at least three neighbors. Count the neighbors that can each be deleted individually by intersecting its neighborhood with some other right neighborhood. The number of such deletable neighbors is a lower bound on its zero budget, independent of how long the right words are.

## Attainment by a shifted zero

Use the alternating universal word (10)^L followed by a long all-one tail. In left type i, put a one in every first slot of a two-bit block, put a one in the second slot only in block i, and take the rest of the tail zero. The universal word fixes exactly the first slots to one within the template, so every left type qualifies.

For V_i replace block i of the right word by 01, moving a zero one slot to the left. The block's first slot becomes free. Its second slot is now forced to zero on the left because the next right slot is one. No extra constraint is created immediately before the swapped block: that slot is the preceding block's zero, or there is no preceding slot. Thus exactly left type i is excluded, and the number of right zeros is unchanged. All present edges attain the claimed weight. Padding separates the sparse-one and sparse-zero roles as in the general representation theorem.

More broadly, any family of deletion queries whose excluded indices are independent sets of the path 1,…,L can be encoded at this same weight: perform the swaps simultaneously on the indexed blocks. Their nonadjacency guarantees that the slot following each swapped block is unchanged, and the preceding slot of every swap remains free. This includes the universal query and all singleton deletion queries, and allows the full Fibonacci family of size F_(L+2) without sacrificing the rate. It is a sufficient family for this rate, not a characterization of all graphs admitting it.

The universal/single-deletion construction was checked against the exact lag-two test in 91,512 incidences through L=64.
