# Sharp noisy multiplication-wedge banks for any squarefree modulus with the unit row removed

Extend [the three-prime proper-row theorem](https://github.com/eliottcassidy2000/math/blob/0b0cf659d2aa0f3b3f36d1cb8dc4321ef94bda8f/research/first-42-three-prime-zero-wedge-without-unit-noisy-bank.md) to n with r≥3 distinct prime factors. Keep all nontrivial proper divisor rows but not the unit row or the full-modulus row. In the folded wedge each threshold type T is a set of primes and a column reports 1 on a row S exactly when T⊆S. Let s₁≤…≤sᵣ be the capacities for the individual prime thresholds: s=1 at 2 and s=(p−1)/2 at an odd prime.

The exact achievable distances are 1≤d≤s₁+s₂. Put
```
M = min(d, max(s_(r−2), ceil(d/2), d−s₁)).
```
The minimum number of distinct physical columns achieving distance d is
```
binom(r,2)d + M − Σ_(i=1)^(r−2)(r−i−1) min(s_i,M).
```
The formula matches the three-prime result. At n=210, ten columns suffice and are necessary to tolerate one erasure (distance two). At n=1155=3·5·7·11, sixteen columns are optimal for one wrong bit (distance three).

## Why only singletons and pairs matter, at every rank

Write a_i for the chosen singleton counts and w_ij for the chosen pair counts. Two distinct singleton rows force a_i+a_j≥d. Compare singleton row {i} to row {i,j}: only singleton threshold j and pair threshold {i,j} distinguish them. So w_ij≥d−min(a_i,a_j) after capping all a_i at d, which can never harm these constraints. Larger threshold types cannot help either lower bound.

These conditions already suffice for *all* proper rows. If the row subsets are incomparable, take a prime in each set difference; those two singleton thresholds alone suffice. If S⊊T, then S is nonempty, so take i in S and j in T\S. The singleton threshold j and the pair threshold {i,j} both distinguish the rows. Therefore discard all other thresholds and take w_ij=d−min(a_i,a_j). The pair capacity is at least max(s_i,s_j) by the totient product, also when one prime is 2. Since a_i+a_j≥d, w_ij≤max(a_i,a_j); all of these tight pair quotas fit. This proves the feasibility range from the two smallest singleton capacities.

## Exact minimization

Sort the selected singleton counts a₁≤⋯≤aᵣ. The capacity bounds remain valid against the sorted capacities. Their total cost, including the pair quotas, is
```
binom(r,2)d + a_r − Σ_(i=1)^(r−2)(r−i−1) a_i.
```
For fixed maximum A=a_r the optimum is achieved by taking every a_i=min(s_i,A). This attains all negative-coefficient upper bounds at once and satisfies a₁+a₂≥d exactly when A≥ceil(d/2) and A≥d−s₁, given d≤s₁+s₂. The cost as a function of A is nonincreasing until s_(r−2) and increasing afterward: before that breakpoint at least one negative term increases by at least the increase of A. Thus choose the displayed M. Every bank is formed by named folded representatives, not by rereading a physical column. The usual coding criterion is 2t+e<d for t wrong bits and e erasures.

As a check, exhaustive enumeration of capacities [1,1,2,3], [1,2,3,5], [2,3,5,6,8], [1,2,2,3,4,5], [2,2,2,2], [1,5,5,5], [5,5,5], and [1,1,2] agrees for all 35 feasible distances, by iterating a_i and taking the tight pair quotas.

This uses the [proper-row divisor-order mechanism](https://github.com/eliottcassidy2000/math/blob/0ce81e1112992e3e5e84453e49932f31c1aee562/research/first-42-multiplication-wedge-sharp-partial-divisor-order.md), the [MC3 frieze zero-mask dictionary](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md), and the [guarded-computation distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) between named query capacity and global correctness. No succinct factoring algorithm or prime-wall result follows.
