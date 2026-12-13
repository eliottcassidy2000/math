# Unequal prices in a noisy parity join: descending order is optimal

Extend the [unit-price cap-12 repeated-read result](https://github.com/eliottcassidy2000/abstract-structures/commit/39822bde39e49fce0d25d4986253c582f9b0cee1). Suppose a single-coordinate query of bit i costs w_i>0, can be repeated, and at most e replies over the entire run are wrong. We want exact parity, not all bits by assumption. Set W=sum_i w_i and order w_1≥…≥w_m.

**Exact worst-case deterministic budgets**
```
fixed:     (2e+1) W
adaptive:  (e+1) W + e max_i (w_i − sum_(j>i) w_j).
```
The adaptive lower bound already holds if the only possible inputs are a single known base and its one-bit neighbors; the upper bound handles all words. For the [eight actual congruence colour corners](https://github.com/eliottcassidy2000/abstract-structures/blob/04f511ff21ea5758ae648a9cbbfcd97759762a98/abstract-concepts/gilbreath-cap12-adaptive-sensitive-star.md), the same result therefore gives the exact arbitrary-price colour-only budget. This does not require an eight-dimensional cube of prime occurrences, only the verified congruence star. Mixed primitive queries, such as charging differently for a gap read versus two colour reads on that gap, are not covered by this equality.

## Upper bound

Read bits in descending price order. With residual lie budget B, repeat the current query until one of its answers appears B+1 times. That answer is correct; if the minority count was t, exactly t lies were spent on this bit. Deduct t from the remaining budget. Cost on bit i is w_i(e+1+t_i−sum_(k<i)t_k), hence the total is
```
(e+1) W + sum_i t_i*(w_i − sum_(j>i) w_j).
```
Use sum t_i≤e. The last coefficient is positive, so the stated maximum is an upper bound.

## Lower bound even with interleaving

Follow the transcript with truthful replies on the base. Every coordinate must reach e+1 queries before the algorithm can stop, since its opposite input can match the base on e replies. Order coordinates by their e+1st query. For any selected i, at its e+1st query change the reply to the opposite bit, and continue giving the opposite on i until e such replies have been spent. On other coordinates always give the base reply. Until this branch contains e zeros and e ones at i, both inputs are compatible; another query on i is then required to distinguish them. Counting the first switched answer, this forces at least 2e+1 queries on i (the case e=0 is the direct no-error argument). All coordinates earlier in the threshold order already cost e+1 queries. Every later coordinate must be queried at least once by the end: otherwise that one-coordinate alternative still matches the entire transcript using the same e lies. After the tied state, choose the base reply for the deciding query, preserving an e-lie transcript on the base. The cost is consequently at least
```
(e+1) W + e*(w_i − sum_(j later) w_j).
```
This holds for every selected i and for any interleaved algorithm's threshold order. Adjacent exchanges minimize the maximum in descending order: with a≥b and later price sum S, placing a then b gives max(a−b−S,b−S)≤a−S, while placing b then a gives exactly a−S. The maximum from other coordinates is unchanged. Sorting proves optimality.

For a fixed bank, transcripts of the base and each opposite input have disjoint radius-e Hamming balls only if their changed coordinate is queried at least 2e+1 times. Repetition achieves this.

## Worked prices

If the four prices are 8,4,2,1, every price minus its tail is 1. At one lie the adaptive optimum is 31, compared with 45 fixed. Despite the query costing 8, the entire worst-case surcharge beyond 2W is just 1; an early discovered lie saves all the surplus checks on the cheaper tail. If all prices are one, the formula reduces to the earlier (e+1)m+e versus (2e+1)m.

The argument is an exact weighted version of the same stack of indistinguishable histories, not a stronger Gilbreath theorem. The price order is a property of repeated readout, not of the prime gaps.