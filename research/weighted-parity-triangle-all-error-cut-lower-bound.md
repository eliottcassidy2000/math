# The weighted parity triangle's mixed advantage is exact for every lie budget

The [branching-triangle strategy](https://github.com/eliottcassidy2000/math/blob/ee4287c5f42213ea6233fc2104d2eb062dd72d93/research/weighted_parity_read_triangle_switch_and_forest_cost_20261213.md) gave the upper bound and verified the first three budgets at prices (a,b,c)=(5,2,6). Here is an all-e lower bound. The primitive inputs are colors x,y and their parity z, with respective positive prices a,b,c; the task is to output z despite e wrong replies.

**Sharp regimes.** Take a≥b without loss of generality. If c≤a, the optimum is (2e+1)c. If a≥2b, a≤c≤a+b, and c≥3b, the optimum is **2ea+c**. If a≥2b and c≥a+b, the optimum is **2ea+a+b**. In particular (5,2,6) has exact adaptive cost **10e+6** for all e≥1 (and cost 6 for e=0).

## A two-tape cut plus one transverse read

Compare the two inputs (x,y)=(0,0) and (1,0). They differ on exactly the x and z reads, not y. Alternate 0 and 1 on the x-or-z queries, treating them as **one** ordered stream, and answer zero on every y query. Until 2e such queries have arrived, both inputs can explain the transcript with at most e lies each. The algorithm must therefore issue at least 2e+1 queries from {x,z} on this transcript. This is an adversarial prefix which can be extended legally by answering truthfully for one compatible input after the first 2e replies in the cut.

If c≤a, these queries already cost at least (2e+1)c, achieved by repeating z alone. If c≥a and the transcript uses any z query, the count forces cost at least 2ea+c. If it never buys z, then it must buy at least one y: with no y or z query the target parity is undetermined even if x is known exactly. Thus in this case the cost is at least (2e+1)a+b. Combining,
```
cost >= 2ea + min(c,a+b)      when c>=a .
```
This argument allows arbitrary adaptive interleaving. It uses only the cost of crossing the sensitive cut and the necessity of a second direction if every crossing queries x.

## Achieving the middle regime

Use the [existing switch rule](https://github.com/eliottcassidy2000/math/blob/ee4287c5f42213ea6233fc2104d2eb062dd72d93/research/weighted_parity_read_triangle_switch_and_forest_cost_20261213.md): query x until one reply appears e+1 times or the two reply counts are exactly e/e. In the balance case all e lies have been spent; query z once. Otherwise the losing answer appeared ℓ≤e−1 times, so x is certified and y can be read with 2(e−ℓ)+1 repetitions. Under a≥2b the cost on this branch is at most 2ea+3b, and by c≥3b this fits 2ea+c. The zero-error case uses the cheaper of c and a+b directly. For c≥a+b and a≥2b, the [weighted independent-colour budget](https://github.com/eliottcassidy2000/math/blob/cf4e0ee172822c66df1375e61a7ba85a28f062d9/research/gilbreath-weighted-adaptive-parity-repeated-reads.md) is 2ea+a+b, meeting the bound.

The asymmetric strict inequalities a<c<a+b yield a genuine gain over either pure bank whenever c≥3b and a≥2b. This is a weighted noisy observation theorem on the three primitive reads; it is neither a result about effective prime counting nor a prime-realization claim.