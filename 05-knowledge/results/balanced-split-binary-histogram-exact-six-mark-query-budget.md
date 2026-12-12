# Binary split histograms take fewer matching queries than signed weights

For each unordered balanced split, allow its weight to be 0 or 1. A query gives the number of those present splits crossed by one named perfect matching. The full precision is the same sharp k digits as for arbitrary signed weights at 2k marks. For binary input, each query lies between 0 and 2^(k−1), so at that precision the count is exact, with no modular collision within a single response.

**Results.** On six marks the exact number of individual matching queries is **nine nonadaptively**, and **eight adaptively in the worst case**. Of the 5,005 nine-position banks, 600 are injective. On eight marks, **25 fixed matching positions** suffice to recover all 35 binary weights. The latter is an upper bound, not an optimum. For arbitrary signed histograms the [full Smith selector](https://github.com/eliottcassidy2000/each-problem/commit/d8ce2de1a3c1a6eb5b601e057f6f2a4a74b1047c) needs all ten or 35 queries respectively, even adaptively; its nullspace witness need not be a difference of two binary vectors. None of these budgets counts combined aggregate queries or different families of rows.

## Exact six-mark searches

Choose the side containing label zero to name each split. The fifteen matching rows each read four of the ten bits. For a fixed bank, encode the tuple of counts in base five and check all 1,024 words. No eight-position bank is injective (6,435 tests), so no smaller one can be. The nine-position bank with zero-based matching indices
```
0,1,2,3,4,5,6,9,13
```
works. Matchings are enumerated by pairing the least remaining label with each possible partner in increasing order, then recursing.

For adaptation, let X be the exact list of inputs still consistent with the transcript. A query is admissible with b steps left if every nonempty answer class X_i can be solved with b−1 steps left. This defines an exact finite decision-tree recurrence; a set of size at most one succeeds and a set larger than 5^b fails. A query constant on X can be omitted. Relabeling makes all possible first queries equivalent, and complement symmetry exchanges answers i and 4−i. In the three first branches 0,1,2, the smallest *total* depths, including the first query, are respectively 6,7,8. This establishes the lower bound in the middle branch and an adaptive decoder on all branches. The replay uses memoization and ordering only, with no heuristic pruning.

## Twenty-five positions on eight marks

A fixed bank is injective on binary histograms iff its integer kernel contains no nonzero vector in {−1,0,1}^35. Indeed any collision gives such a difference, and every ternary difference is a difference of two binary assignments. The following bank is certified using a rank-25 elimination modulo 101:
```
47,48,95,29,67,96,4,45,25,37,38,21,24,72,97,85,31,35,51,88,10,81,16,61,80
```
Each nonzero ternary difference must be nonzero on its ten free coordinates, since the other 25 coordinates are determined by them modulo 101. Enumerate their 59,048 nonzero assignments. In every case some pivot coordinate is not in {−1,0,1} modulo 101. This proves injectivity over the integers, hence also for the exact query counts taken modulo 16. The proof does not require an assumption on input sparsity and does not depend on how the bank was found.

For comparison, the elementary entropy lower bound for any fixed binary bank is n/H(Binomial(2^(k−1),1/2)), with n the number of split types and H the Shannon entropy in bits. Uniform independent input bits have entropy n, an injective fixed transcript preserves it, and each query has the indicated marginal law. At eight marks this gives at least 14; the interval from 14 to 25 is not resolved.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/2954e0e61ec712cf596540dbe0710f9def2fc9df/research/replays/balanced-split-binary-adaptive-and-eight-mark-bank.js).
