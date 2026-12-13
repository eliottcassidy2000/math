# Dissociated fold controls: pointwise completeness versus sparse common chronologies

A word a_1,...,a_n of positive integers acts by the successive folds x↦|x−a_i|. Assume the driver set is dissociated, i.e. its subset sums are distinct. Let M=max a_i. Write Z_i for the nonnegative zero preimages of the suffix starting at i. The full pointwise zero deck, allowing a different order for each entrance, has size 2^(n−1): it consists of all the absolute signed sums of the drivers. The new distinction is how much of it any **one common order** can realize.

## Sharp full-coverage criterion and quantitative partial coverage

For every integer 0≤k≤n−1, every ordering satisfies
```
|Z_1| ≤ 2^(n−k−1) + sum_(i=1)^k floor(a_i/2).
```
More precisely for i<n,
```
|Z_i| = |Z_(i+1)| + #{y in Z_(i+1): y < a_i}.
```
The last suffix has Z_n={a_n}. A common order covers the full deck if and only if it is reverse-superincreasing: a_i > sum_(j>i) a_j for every i<n. In particular full coverage costs M≥2^(n−1), with equality forcing the chronological drivers 2^(n−1),...,2,1.

**Proof.** Unwinding any zero gives an absolute signed sum; each suffix inherits dissociation, so a nonempty suffix has no signed zero, and all its signed sums lie in one integer parity. Conversely for a positive signed entrance x, choose any driver given a positive sign. Subtract it and, if the residual is negative, negate all remaining signs. The next absolute residual is the fold output; repeat until the empty residual is zero. A nonempty remaining suffix cannot have signed sum zero. Since there are 2^n different signed sums and opposite sign vectors pair, the pointwise size is exactly 2^(n−1).

For fixed order, each y>0 always gives the preimage a_i+y, and gives a second preimage a_i−y exactly when y≤a_i. Equality would be a signed relation on the original set, so does not occur. The two branches are disjoint and injective. There are at most floor(a_i/2) positive integers of any fixed parity strictly below a_i. The last n−k ticks can contribute at most 2^(n−k−1) starting heights; then charge only the extra branches of the first k ticks. For full coverage every level must double. The maximum value of each Z_(i+1) is the sum of its suffix: all plus branches attain it and signed sums cannot exceed it. Thus doubling everywhere is exactly strict suffix dominance. Induction gives the usual dyadic minimum and its equality case.

Put eps=M/2^(n−1). If eps≤1, take k=ceil(log₂(1/eps)), which lies in [0,n−1] because M≥1. The fraction of all pointwise zeros realized by a common order is at most
```
eps · (1 + ceil(log₂(1/eps))/2).
```
Thus any family with eps→0 requires a growing number of common orders to cover its signed deck, at least the reciprocal of this bound. This is stronger than the simple qualitative statement that one order does not suffice.

## Sources, scope, replay

[Hardy's non-Helly cooling witness](https://github.com/eliottcassidy2000/math/blob/7223326757713b84f0969bb9aae2e64ff32e6d90/research/hardy_gilbreath_pairwise_cooling_nonhelly_free_order_20261213.md) separates pointwise/pairwise repair from a common order. [Euler's low-spectrum fold construction](https://github.com/eliottcassidy2000/abstract-structures/commit/85c8397e51e88288bc21b334109f1cd192525e3f) concerns pointwise attainability. In the [older marked tournament clock](https://github.com/eliottcassidy2000/math/blob/0a5aa04bc85d3edb5d957d6e9512f635f5b1cd81/05-knowledge/results/chanpak_matching_folds_branching_20261122/ERASABLE-CLOCKS.md), independent choices only produce exponential growth at a marked active port; here short intervals control the new inverse branches. These are different objects.

The distinct-sums requirement matches the formulation in [Dubroff–Fox–Xu](https://arxiv.org/abs/2006.12988). The already published [Lean disproof of Erdős #1](https://github.com/tadamcz/erdos1/blob/0e395153306f34b3829d118b85bdd704136f2843/README.md) provides sets with eps arbitrarily small. Consequently the diverging cover number is realized on actual positive integer driver sets. This is a new chronology consequence of that external result, not a new resolution of an open Erdős problem, and not a restriction on prime diagonals.

**Replay.** Enumerated all dissociated subsets of {1,...,12} of sizes two through six: 433 sets and 5,520 orderings. In each ordering unwind Z through the exact two preimages above and check the bound at every k, the criterion for full size, and equality of the union of all zero preimages with the absolute signed deck.
