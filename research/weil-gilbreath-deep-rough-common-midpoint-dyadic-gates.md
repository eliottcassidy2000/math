# Shared midpoint lifts the deep prime-adjacency gate through mod 32

**Proved and finite-exact.** This strengthens the [deep rough adjacency two-residue gate](https://github.com/eliottcassidy2000/math/blob/20b750b28e636e9ac78079f699d22c4c11a9582c/research/nemenyi-gilbreath-deep-rough-adjacency-two-residue-gate.md), not the much shallower [one-true-interior-prime chamber construction](https://github.com/eliottcassidy2000/math/blob/4c1095f3eb40543676418f0f56b98db490d8146a/research/erdos-gilbreath-one-actual-interior-prime-every-ferrers-chamber.md). The [fixed-prefix all-prime ambiguity](https://github.com/eliottcassidy2000/math/blob/fa75350978688db9f9d18f8745daee131a12b806/research/hadamard-zeckendorf-gap-law-two-atoms-and-prime-adjacency.md) is a third, separate problem: knowing endpoints are prime does not prove adjacency.

## Bound

Let Q≥5 be odd, H≥1 with H²<Q, and let I be an interval of length L≤Q in (Q²,Q²+2QH]. Record the histogram R_r of Q-rough survivors modulo M=2^j. For each potential midpoint residue a, set

    S_a(M) = {a²−b² mod M : b opposite in parity to a}.

Then the number of actual primes in I is at least

    ∑_r R_r − min(1+floor(√L/2), max_a ∑_{r in S_a(M)} R_r).

In particular if there are two interior survivors that fit no *common* S_a(M), they cannot both be composite. Use the already-proved multiplication-band separation: every rough composite inside I comes from the same integer midpoint A, and its radius b has opposite parity. They are all in S_(A mod M); the original bound on the number of available radii is unchanged. No independence or endpoint approximation enters. Using all a gives a conservative test that does not need to identify the midpoint.

At M=8 the distinct sets are {1,5}, {3}, {7}; at M=16 they are {1,13}, {5,9}, {3,11}, {7,15}; at M=32 they are

    {1,13,17}, {5,9,25}, {9,21,25}, {1,17,29},
    {3,11,19,27}, {7,15,23,31}.

For even a, the odd square values are all 1 mod 8 modulo 32, and a² is 0 or 4 mod 8. For odd a, subtract the even square residues {0,4,16} from one of 1,9,17,25 modulo 32. At any mod M with M≥8 divisible by 8, odd square units are exactly 1 mod 8 (use the standard odd-root lift, or inductively replace b by b+2^(j−1) when lifting from 2^j to 2^(j+1)); hence a 3-mod-4 rough composite shore gives nothing beyond the shared mod-8 class using this all-midpoints test. The surviving refinement is on the even-radius shore. For example, two survivors that are 5 mod 8 must agree mod 32 to both be composite: b/2 odd gives b²≡4 mod 32, so both readings must be A²−4.

These are three typed cross-tests: the [octal square table](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/fermat-offset-larger-sieve-and-marked-octal-rails_20261215.md) provides the two radius rails, not a Fermat factor criterion; the [dyadic read refinement](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/rule30-mod16-exact-mixed-error-erasure-table.md) motivates retaining the physical residue labels rather than their coarser count; the [nested Petersen seams](https://github.com/eliottcassidy2000/math/blob/dd87db78d7ba8ff41231a2ac905778ed38ea6c4c/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md) furnish a separate example where individual feasibility fails to guarantee common feasibility. None of these imports a primality theorem.

## Exact fixtures and scope

With exactly two intervening rough survivors, each new level can strictly improve on the preceding gate:
```
first distinguishing modulus | Q  H | endpoints  | intervening rough survivors
8                            | 9  2 | 101,109    | 103,107
16                           |13  3 | 191,199    | 193,197
32                           |39  6 | 1931,1951  | 1933,1949
```
For the first row the two surviving flanks of the familiar 2/8-sandwich are both 3 mod 4 but opposite mod 8. For the last row the two survivors are both 13 mod 16 but split as 13 and 29 mod 32; the common-midpoint catalogue separates them. Trial division verifies the lists and finds both survivors prime in each fixture. Independent finite sweep for odd Q≤501 at H=floor(√(Q−1)): among 77,506 parameterized same-mod-4 pairs with prime endpoints of span ≤Q and exactly two intervening rough survivors, mod 8 newly excludes 24,745, mod 16 another 22,718, and mod 32 another 1,529. A window counted for different Q is intentionally counted more than once.

This retains a shared midpoint while its partners vary, but only in a square-root-depth sieve and a short height band. It cannot yet discriminate the moving almost-prime chamber constructions, and does not prove Gilbreath.
