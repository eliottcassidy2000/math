# An exact upper-tail law for negative parity blocks

The [equal-weight/one-zero moment switch](https://github.com/eliottcassidy2000/abstract-structures/blob/3b2bda4c99b65822e06aca597c83d55f03fae38f/abstract-concepts/negative-parity-switch-unique-every-block-length.md) optimizes the exponential moment. Maximizing a **tail probability itself** is different, even at the very top of the support. The exact answer there has a staircase of intermediate two-level optimizers, not just the two moment optimizers.

Let ε be uniform on sign vectors with an odd number of minus signs, m≥5. For nonnegative weights w with Σw_i²=1 and threshold t>√(m−4), the maximum of Pr(Σw_i ε_i≥t), multiplied by 2^(m−1), is the largest r∈{0,…,m} such that
```
r=0,  or  r=1 and t≤sqrt(m−1),  or  r≥2 and t≤sqrt(m−4+4/r).
```
The singleton optimum is attained by making r designated weights equal and all others equal, in proportions (r−2)/r : 1 for r≥2; for r=1 set the designated weight to zero. At the boundary t=√(m−4) the exact maximum count is **max(m,8)**. The 8 comes from four zero weights and four possible singletons plus four possible triples on those zeros. Thus the case of a short block m=5 already distinguishes the threshold tail from the exponential-moment optimization.

## Proof of the singleton formula

For a negative-address set A, write S_A(w)=Σw_i−2Σ_{i∈A}w_i. If at least r singleton addresses reach t, average their r linear inequalities. On the r designated indices the mean coefficient is 1−2/r, and it is 1 elsewhere. Maximizing this coefficient vector on the nonnegative part of the unit sphere gives √(m−1) for r=1, and √(m−r+r(1−2/r)²)=√(m−4+4/r) otherwise. Its maximizing weights have the asserted proportions, so the r singleton scores all attain the average simultaneously. This yields the exact largest possible count of singleton addresses. For r between 2 and m−1 the tail extremizer may be chosen with the two stated levels; it is generally neither of the two moment optimizers.

## Why triples cannot beat it at the top

For thresholds t≥√(m−4)>0, five or more negative indices cannot reach t: their maximum is at most √(m−5) by Cauchy–Schwarz on the complement. More generally, if A and B are two different addresses reaching t, the mean of their two coefficient vectors has coefficient +1 outside A∪B, −1 on A∩B, and zero on the symmetric difference. Thus
```
t ≤ (S_A+S_B)/2 ≤ sqrt(m−|A∪B|).
```
Above √(m−4), there can be at most one triple, and if there is one then any feasible singleton belongs to it. Hence the triple can give at most four addresses including itself. A triple is impossible above √(m−3). At or below √(m−3), four singletons already attain that count by the formula, without needing a triple. This completes the strict-interval result.

At t=√(m−4), a triple with an outside singleton, or a pair of distinct triples, can coexist only if their union has size four and equality holds in the mean bound. Equality forces **all four weights in that union to be zero**, all others equal. Those weights have exactly the eight odd subsets of the zero set reaching the threshold. Without either of these co-occurrences, a triple contributes at most four reports including itself. Without a triple, there are at most m reports, and equal weights attain m. Taking the larger count proves the boundary case.

The union step is a simple marked-support obstruction: one cannot infer a large-deviation extremizer just from which weighting maximizes the log moment. Here it gives an exact count of extreme rows in a negative-parity component of the [random Chowla parity model](https://github.com/eliottcassidy2000/abstract-structures/blob/d409a1edb5b60acb9ef4cc9d89732c703eee87ee/research/random-chowla-parity-block-sharp-gaussian-constant.md). It is not an arithmetic statement about fixed Liouville signs.
