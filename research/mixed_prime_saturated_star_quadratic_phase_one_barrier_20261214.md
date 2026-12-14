# A quadratic phase-one barrier for saturated one-block stars

Let t≥3 and D=2^(t−1). There exist banks of t primes in [M,(1+t⁻³)M], all congruent to 1 mod D, with the following property: among **saturated weighted singleton stars** in one block, the first cost of fractional phase 1/D is
```
    (1/2+O(1/t)) t S,       S = sum of the sheet primes.
```
Here saturated means the center is past all residual-height breakpoints. The statement even permits mixed signs. Thus the order tS in [Lagrange's general saturated construction](https://github.com/eliottcassidy2000/math/blob/0a8f40dfb54b53278e5ae30c73e40c2909323327/research/mixed_prime_one_block_weighted_star_dyadic_saturation_20261214.md) cannot be uniformly improved by staying in its eventual linear tails. It is not a lower bound for unsaturated stars or for the true cycle-trade conductor; in particular it does not conflict with the [exact four-sheet cutoff](https://github.com/eliottcassidy2000/math/blob/6f27b1fbfe93a7995f21ff965025f767739041be/research/weil_mixed_prime_2357_exact_eighth_saturation_20261214.md).

## Multiplier carries price the phase

Use the exact sorted-weight tail formula. For positive center and all shifts in its own cube coefficient sign, the sorted positive weights w_i=m_i p_i give
```
    C = c + w_t + D^(-1) sum_(i<t) 2^(i−1) w_i,
    c >= W−w_t,             W=sum_i w_i.
```
Here p_i denotes the sheet assigned to the ith sorted weight. In particular C≥W. Were there a cheaper candidate than M[t(t+1)/2−1], all m_i would be below t². With the stated tight width, weights are then sorted exactly by multiplier (apart from ties of the multiplier itself): m(1+t⁻³)<m+1 for m<t². Each w_i is congruent to m_i mod D. Put d_1=m_1−1, d_i=m_i−m_(i−1) for 2≤i≤t. The phase numerator, modulo D, is
```
    −1 − sum_(j<t) 2^(j−1)d_j .
```
Phase 1 requires the last sum to be D−2 mod D. The total multiplier mass is t+sum_(j≤t)(t−j+1)d_j. Carrying two units of d_j into one unit of d_(j+1) preserves the residue and strictly lowers the mass. At j=t−1 simply delete the pair, and d_t can be zero. Hence the unique cheapest differences are the ordinary binary digits of D−2: d_1=0, d_2=…=d_(t−1)=1, d_t=0. Their total multiplier mass is t(t+1)/2−1, the desired contradiction. This exact carry argument avoids counting all partitions and identifies the costly phase explicitly.

Conversely use multipliers 1,2,…,t−1,t−1, then set c=W−w_t. The confined prime window makes them appear in multiplier order and the same phase identity gives 1/D. The exact cost is W+O(tM), since the normalized weighted tail coefficient is bounded by w_t. As S=tM(1+O(t⁻³)), the lower and upper bounds give the stated asymptotic. For each fixed t choose M sufficiently large: the [prime number theorem for arithmetic progressions](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/an-elementary-proof-of-the-primenumber-theorem-for-arithmetic-progressions/4777B9A63C6938A14FA318C1BB593CE4) gives arbitrarily many primes in the fixed relative-width interval in class 1 mod D. No uniform prime-gap estimate as t grows is needed.

## Why signed saturated tails do not bypass the obstruction

For arbitrary signed weights, the [signed singleton-star height formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md) remains valid with the prime weights replaced by their multiples, by the same sitewise maximization. Once the center is past the largest signed residual (or below the smallest), the only fractional contribution is twice the mean maximum from a single sign class. With u<t members this has denominator at most 2^(u−1), so cannot carry the full phase 1/D. The sign choice and tail direction that can carry it reduce by simultaneous reversal to the case already proved. A missing shift has the same smaller-denominator effect.

## Archive draws

- [Kaprekar registers and decimal tournament shelves](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/05-knowledge/results/chanpak_kaprekar_decimal_20261123/README.md) motivated considering an actual normal form for the carries, rather than counting residues one at a time.
- [Paley cycle partitions / BIBD](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/04-computation/partition_bibd_connection.py) separates a global count from the exact packing of its units. Here one legal carry strictly reduces cost, giving a constructive minimum mass.
- [Gilbreath's two prime-residue rails](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/research/gilbreath_prime_residue_gate_two_rails_20261214.md) suggests isolating the common prime congruence class before reasoning about order; congruence simplifies the phase while the narrow real interval fixes multiplier order.
