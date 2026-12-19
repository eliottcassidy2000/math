# Erdős #422: split the permanent-hole budget at the first crossing

The earlier [downward-variation theorem](./erdos422_hofstadter_q_downward_variation_omission_density.md) gives a finite-prefix inequality and deduces positive permanent omission density under a limsup drop ratio below 1/25. Keeping the first-crossing mark improves that sufficient ratio to **1/18** and separates many small drops from a few large drops. This is conditional on global legality and on the drop budget, not a solution of [Erdős #422](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB422%C2%BB/).

Use the earlier notation M_N=max_{n≤N} Q(n), R_N=total downward variation, G_N=number of strict drops, and S_N=number of distinct visited values. Its exact finite inequality is equivalently
```
7 S_N ≤ 6 M_N + 6 R_N + 12 G_N + 7.
```
Set ρ=limsup R_N/M_N and κ=limsup (12G_N−R_N)_+/M_N. Assume ρ<1. If P(X) counts permanent omissions in [1,X], then
```
liminf P(X)/X ≥ max(0, (1−7ρ−κ)/7).
```
In particular κ≤11ρ so the lower density is at least (1−18ρ)/7 whenever that expression is positive. With γ=limsup G_N/M_N one can also use κ≤11γ. Thus a few large drops cost less than an equal cumulative number of unit drops.

## Exact first-crossing lemma

Write t for the first index with Q(t)>X, and use subscripts 0 for statistics through t−1. A globally defined Q is unbounded, as in the earlier proof, so this crossing exists. Let Y=min_{n≥t} Q(n), attained at some n*. All later visits to [1,X] are contained in [Y,X]. More importantly, all the decline from the running maximum at n* to Y happens at or after t: the maximum exceeds X, and *no earlier index* exceeded X. Hence
```
R_(n*) − R₀ ≥ M_(n*) − Y.
```
Before the crossing, exactly S₀ distinct values in [1,X] have been seen. Thus the fully finite part of the argument, once the future minimum Y is supplied, is
```
P(X) ≥ X − S₀ − max(0,X−Y+1).
```
This is the difference between the two records that matters: the early drop ledger pays for S₀, and only the new suffix drop ledger buys any repairs.

Fix η with ρ<η<1. For large X the bound R_N≤ηM_N applies at both t−1 and n*. The preceding inequality gives
```
Y ≥ (1−η)M_(n*) + R₀ ≥ (1−η)(X+1)+R₀.
```
Therefore the number of labels potentially repaired at or after the crossing is at most η(X+1)−R₀; that right side is nonnegative because R₀≤η M₀≤η X. Substitute the finite-prefix inequality for S₀ to obtain
```
P(X) ≥ (1/7−η)X + (6/7)(X−M₀)
       − (12G₀−R₀)/7 −1−η.
```
Bound the positive part of 12G₀−R₀ by (κ+o(1))M₀≤(κ+o(1))X and send η down to ρ. This proves the asserted density. The same proof applies to an arbitrary unbounded integer tape satisfying the stated prefix inequality. It does not assume that the sequence remains above X immediately after its first crossing.

The carry test is analogous to the [Collatz first-crossing mark](https://github.com/eliottcassidy2000/math/commit/184abb2f55489b3795512c7e7bd50b921646e122): recording a later return alone is insufficient to allocate the budget to the correct side. The [nested Q crash ledgers](https://github.com/eliottcassidy2000/math/commit/d59291eed3df5bd155dfa0918e8703c78b00c658) give related disjoint accounting for individual first late returns, without asserting this hypothesis on the whole tail.
