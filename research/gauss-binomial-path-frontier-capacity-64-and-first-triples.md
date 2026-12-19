# Capacity 64 has a three-pair binomial frontier; 128 already needs triples

This follows [Euclid's capacities 8, 16 and 32](https://github.com/eliottcassidy2000/abstract-structures/blob/ab8f68e82d4cd95c21726a79683af72226ed82c5/abstract-concepts/moonshine-binomial-path-frontier-8-16-32.md) using the [pinned two-unit path product theorem](https://github.com/eliottcassidy2000/math/blob/cc684574b53b460d96b310e8cb2f8e241bf337f3/research/weil-wired-path-binomial-product-frontier.md). A factor with index j means binom(P,j). Compare path multipliers by divisibility with edge count fixed.

**Capacity 64, all lengths.** The minimal one-edge indices are (1,2,4,8,10,16,24,28,32). A product of those factors is undominated if and only if it avoids the three pairs
```
(2,10), (2,28), (10,24).
```
The domination replacements are (1,4), (1,8), (4,4), respectively; the quotients are 7509579, 7962030629, 94046013139565795. All surviving multisets give distinct multipliers. Therefore the exact count at length d is
```
binom(d+6,6) + 2 binom(d+5,6).
```

The forbidden graph is a four-vertex path (24,10,2,28), with five free indices. Its three maximal allowed supports are obtained by adding (24,2), (24,28), or (10,28) to the free indices. The following strictly positive valuation weight rows expose exactly those three supports, respectively. Prime order is (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61).
```
75 35 5  5  50 5 55 35 5 5 31 51  5  5  5 5 5  79
110 70 5 5 122 5 90 35 5 5 22  5  5  5  5 5 5 123
95 120 5 40 10 5  5  5 5 5  5 25 25 25 25 5 5  25

Scores in index order:
450 450 450 450 585 450 450 531 450
660 695 660 660 867 660 660 660 660
570 755 570 570 570 570 730 570 570
```
Multiplying factors adds scores. A product supported on a minimizing support is undominated against *all* products: strict division would lower its score, but every factor scores at least the common minimum (including nonminimal row entries, since each is divisible by a minimal one). This proves the list at all lengths. For uniqueness the 9×9 valuation minor at primes (2,3,7,19,11,17,5,31,37), with columns in the indicated index order, has determinant −36. The generating function for supports of the four-index path assigns t/(1−t) to a used index and has terms 1+4t/(1−t)+3(t/(1−t))². Multiplying by (1−t)^−5 for the free indices gives (1+2t)/(1−t)^7.

**Capacity 128, genuine three-edge obstructions.** All three pairs in (4,28,36) are undominated, but the three-factor product is divisible by the product at (1,2,32), with strict quotient 7836952191233681103543505523125. Exhaustion finds 27 forbidden multisets of length two, six new minimal forbidden multisets of length three, and none new at length four. This is a finite classification through four, not a bound on all minimal forbidden lengths at 128.

## Why a universal positive score is the exact test for no cross-edge trades

For any finite list of one-edge minimal valuation vectors v_i, let W be the real span of v_i−v_0. All weak compositions at all lengths are undominated if and only if there is a strictly positive vector c assigning one common score to every v_i. One direction is the scoring proof above. Conversely if W contains a nonzero nonnegative vector, rational polyhedral elimination gives a rational one; clearing denominators expresses it as a difference of two equal-length multisets and gives a strict trade. If W has no such vector, it is disjoint from the compact simplex {u≥0, Σu=1}. Strict separation of the simplex from the subspace gives a functional orthogonal to W and positive on every coordinate vector. Thus a positive common score is not only a convenient certificate: it is necessary at this all-length level.

Equal scores do not prove distinctness of multipliers; the rank certificate is a separate step. None of these statements identifies a pinned path with the whole sewing problem.
