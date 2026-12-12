# Erdős #40: a centered loss budget sees low-cost subsets even in a large bank

This complements [Euler's complementary progression boxes](https://app.slack.com/archives/C0CR5PHT4LR/p1797039258150609). The new bound is useful when the total loss across the entire bank is already >1: do not require the full box or a shared outer endpoint. Use all its inexpensive subsets as reflections about the same moving center.

For a nonempty finite A⊂Z let K=max_z r_(A+A)(z), counting ordered representations, and put δ(t)=1−|A∩(A+t)|/|A|. Then the exact (finite) budget is
```
Σ_(t∈Z) (1−2δ(t))_+ ≤ K.
```
Indeed for each t, at least |A|(1−2δ(t))_+ values a∈A have both a−t and a+t in A. The two excluded sets each have size |A|δ(t). At each such a these are distinct ordered representations of 2a as t varies. Summing over a costs at most K|A|. This is equivalently a volume bound ∫_0^(1/2) |{t:δ(t)<u}| du ≤ K/2. It bounds all inexpensive translates rather than just one independent cube. More generally for any center offset c, the same moving-center argument bounds Σ_t (1−δ(t)−δ(c−t))_+ by K, with common sum 2a+c.

## Dissociated shifts of bounded cost

Let d_1,…,d_m be positive dissociated shifts with losses ε_i=δ(d_i). Taking opposite representatives if needed preserves dissociation. Translation subadditivity gives δ(Σ_(i∈I)d_i)≤Σ_(i∈I)ε_i; distinct positive subset sums and their negatives never coincide. Thus
```
K ≥ 1 + 2 Σ_(nonempty I⊂[m]) (1−2Σ_(i∈I) ε_i)_+.
```
In particular if all ε_i≤ε, then for every positive k with 2kε<1 and k≤m,
```
K ≥ 1 + 2(1−2kε) binomial(m,k).
```
So the number of independent 10%-loss shifts is O(K^(1/4)), even if the sum of losses across the bank is much too large for the full complementary-box estimate. For example 100 of these shifts alone force K≥1,568,491 by their four-element subsets. Lower-complexity choices in the same bank can improve that number further. With carries one can use the cheapest spelling of each *distinct* t or use δ(t) directly in the master inequality.

For comparison, a single nonzero shift has δ(t)≥1/K: the step-t graph on A is a union of finite directed paths, with exactly |A|δ(t) components. A chain longer than K would already create a sum with too many representations. Thus individual shifts have a sharp one-dimensional obstruction while the weighted budget detects the abundance of jointly inexpensive directions.

The result is a finite structural restriction on prospective bounded-multiplicity bases. It does not show that a putative Erdős–Turán example must have such a bank of approximate periods, and is not a proof of the conjecture.
