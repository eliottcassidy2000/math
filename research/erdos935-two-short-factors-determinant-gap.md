# Two short factors improve the threshold-12 exponent to 1/50

This strengthens the [one-short-factor bound](https://github.com/eliottcassidy2000/math/blob/65c74602c156a836a9091a739f7fb6c902822174/research/erdos-935-threshold12-fourth-anchor-factor-power-saving.md) on the actual integer threshold-12 example. There is no assumption of abc, and this is not a proof of Erdős #935.

**Two-factor lemma.** Fix an integer k≥3 and a finite set S of exceptional primes. The number of W≤Y such that every prime outside S occurring in either W−1 or W+1 has exponent at least k is O_(k,S)(Y^(2/(2k+1))). Ignore W=1. In the fourth-anchor setting take S={2}, k=12. The odd valuations of both W−1 and W+1 are inherited intact from the neighboring site W⁴−1, since their odd primes are absent from its other factors. The original four placements all contain this neighbor. Consequently the number of candidate starts up to X is **O(X^(1/50))**, rather than O(X^(1/48)). In fact the exponent also works for fixed bounded discard on W⁴−1: enlarge S by the primes ≤ that bound. The anchor W⁴ still must be exact.

## Proof

Write each eligible short factor n = b a^k canonically. At p in S put its entire exponent in b. At p outside S put nothing in b when the exponent e is divisible by k; otherwise put exponent k+(e mod k) in b. The nonexceptional part of b is (k+1)-full. If B denotes the possible coefficient set, then # {b∈B : b≤T} = O_(k,S)(T^(1/(k+1))). Indeed, (k+1)-full integers are O_k(T^(1/(k+1))) by grouping exponents by residues; sum this bound over the S-smooth part using the convergent Euler product. Dyadic summation yields
```
sum_(b∈B, b>T) b^(−1/k) ≪ T^(−1/[k(k+1)]).
```

In one shell Z≤W<2Z, the bad tail, where at least one coefficient exceeds T, therefore has at most O_(k,S)(Z^(1/k) T^(−1/[k(k+1)])) roots: count a on that side and take a union bound.

For the other roots write W−1=b a^k, W+1=c d^k. **A fixed ordered pair (b,c) occurs at most once in a sufficiently large dyadic shell.** For two such roots W,W', compare the positive integers P=a d' and Q=a' d. Their kth-power ratio is
```
(P/Q)^k = ((W−1)(W'+1))/((W'−1)(W+1)) = 1 + O(1/Z).
```
Also P,Q ≪ Z^(2/k). Thus |P−Q|≪_k Z^(2/k−1)<1, so P=Q and the displayed equality forces W=W'. This uses the integral cross-determinant, not just two independent real estimates on the factors.

Hence the small-coefficient contribution is O_(k,S)(T^(2/(k+1))). Balance the two bounds at T=Z^((k+1)/(2k+1)), and sum geometrically over dyadic shells. The same lemma applies with W^(2^a)−1 in place of W⁴−1 by taking the two linear factors first; the exponent is then 2/[2^a(2k+1)] in the anchor size.

## Replays and archive connection

Canonical factor decompositions and coefficient-pair uniqueness were replayed at 1,199,990 root/parameter combinations (151 live pairs, including small shells) for k∈{3,4,5,6,12}, S={2} and S={2,3,5,7}, W≤120,000. The proof does not depend on these checks. The mechanism connects [dominant-monomial squareclasses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md) with bounded-height projective separation: keep the two coefficients as marks, then the determinant is forced below one. The next arithmetic question is whether the additional marked factor W²+1 can remove any remaining placements.
