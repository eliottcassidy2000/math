# Exact unequal-path subdivision by a curried fill rule

For the [shared-lie-budget subdivision problem](https://github.com/eliottcassidy2000/abstract-structures/commit/c9ba5a16bfbb116b8c8b0a68f1559887ba97eae2), suppose the old disjoint paths have positive prescribed prices W_1,…,W_k. Keep their boundaries and permit at most n pieces total. The robust adaptive cost is (e+1)ΣW_i+eD, where one must minimize D. Here is an exact finite selector for arbitrary prices. It complements the closed equal-price formula and the binary-digit equality criterion; it does not require guessing any piece lengths.

**Feasibility at a proposed D.** A word of length at most n over the k old path names says which path receives each piece. For that word maintain amounts s_i already filled. At a letter i, fill by
```
x = min(W_i − s_i, D + Σ_j s_j),       s_i ← s_i+x.
```
At the end accept iff all paths are full. Try all words, or propagate states of length t and discard any state coordinatewise dominated by another at the same t. Ignore zero-sized pieces; the budget is an upper bound.

**Why the rule is exact.** If pieces are listed from the cheapest up, the weighted independent-query theorem says that D is feasible iff each piece is at most D plus the total of its predecessors. In fact any feasible order can be sorted: if a>b are inverted, moving b first is feasible (a already fitted), and then a acquires more preceding mass. The final total of the pair is unchanged. Thus ordering and assigning pieces can be curried into a single word over old paths.

For a fixed word, the greedy fill dominates *every* feasible fill coordinatewise after every letter. Indeed its new i-coordinate is min(W_i,s_i+D+Σs), which is nondecreasing in every previous coordinate, and all unmodified coordinates retain the induction. Therefore no word can be rejected by greedy if any allocation with that word would have worked. The same monotonicity proves validity of dominance pruning across words.

**Exact optimization.** For rational prices, scale to integers. For a fixed word, each filled amount is a nondecreasing piecewise-linear function of D, and every linear piece has integral slope and intercept. A slope of any partial total after t steps is at most 2^t−1: one step can at most double the previous total and add D. Hence the first D where a word fills every path is rational, with reduced positive denominator at most 2^n−1. Exact optimization is possible either by carrying the linear pieces through each word, or with rational search plus the feasibility test and denominator bound. At least one feasible word exists if n≥k; the old paths themselves are feasible for sufficiently large D. No polynomial-time claim is made.

**Strict example.** Prices 4 and 2 with one new mark have the published tail lower bound D≥6/7, but the optimum is D=1. Splitting the price-2 path leaves the price-4 query with a tail of total 2, so costs at least D=2. Splitting the price-4 path into x and 4−x with 0<x≤2 leaves the sorted ascending bank (x,2,4−x). The deficit is max(x,2−x,2−2x), minimized at x=1. The optimal selector balances the two small constraints rather than trying to realize the unconstrained geometric bank. This remains a design result for independent primitive reads, not a statement about permitted marked queries on actual primes.
