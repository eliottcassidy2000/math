# Exact punctured distance for p+r merged clock nodes, including six at 3

The [complete delay-bank distance](https://github.com/eliottcassidy2000/math/blob/857ecbb7ea1dcdbe2a53d65e8af6cc66961b62e4/research/fermat-delay-bank-noisy-period-distance-and-budget_20261215.md) gives an averaging bound on smaller banks. For one unit cluster with s=p+r nodes, 1≤r≤p, there is an exact formula for every fixed bank, including repeated delays and ones that do not cover a full period.

Let w_uv count the delays whose low and high digits mod p² are u,v∈F_p. Put n_u=Σ_v w_uv and b_u=n_u−max_v w_uv. Write c=p−r+1 and b_(1)≤···≤b_(p) for the order statistics. At common precision N exceeding the largest Smith exponent of the consecutive evaluation matrix, the exact distance between distinct independent-register reports is
```
min( min_u n_u,  b_(1)+···+b_(c) ).
```
Thus repeated or missing phases are priced directly, not by their average over translations.

## Proof

The [residue jet test](https://github.com/eliottcassidy2000/math/blob/2ac73f23334afe6362b8bd93bcb22ad48f6fdd2a/research/fermat-delay-row-lattice-and-equal-cost-jet-test.md) and Lucas's digit formula reduce the Hamming support to functions
```
A(u) + v B(u),  with A arbitrary on F_p and deg B < r.
```
Indeed exponents j=0,…,p−1 span all low-digit functions, and j=p,…,p+r−1 supply the binomial basis for v times the degree-<r low-digit functions. The factor from the common clock residue is nonzero, so it does not affect support.

If B=0, A can be supported in exactly the lightest row and no nonzero A can do better. If B≠0, at least c rows have B(u) nonzero. In each of them at most one high-digit class vanishes, and A can make it the heaviest class independently in every row. Choose B to vanish exactly on the other r−1 rows (a product of those r−1 linear factors); its support can be exactly the c cheapest rows as measured by b_u. On its zero rows set A=0. Hence the second bound is also attained. As in the full-period proof, reduce the first nonzero digit of each integral report difference for the lower bound; every residue jet is attainable in the last digit at N above the largest Smith exponent for the upper bound. This is fixed-bank whole-report Hamming distance, not a result about metrological digit noise or a shared nonlinear parent.

## Sharp consequence that period averaging misses

At full two-digit jet capacity r=p, c=1. For a target distance D, **each row** must have n_u−max_v w_uv≥D. Given n_u, the best distribution balances its p high digits, giving b_u=n_u−ceil(n_u/p). Hence the exact minimum total reports is
```
p ceil(pD/(p−1)).
```
Take p=3 and six merged nodes, e.g. 1,4,7,10,13,16; the largest Smith exponent is 6, so use at least seven digits per reply. Correcting one bad whole report asks for D=3. The exact minimum is **15**, while full-period averaging only forces 14 (the nine-slot full period has distance 2). Use five reports at each low digit, with high-digit multiplicities (2,2,1). No bank of 14 can avoid a low-digit row of at most four, whose cheapest nonzero affine read has weight at most two.

This is the delay analogue of the [prime-power wheel coverage tariff](https://github.com/eliottcassidy2000/math/blob/cc922a62357f368297d7d448d959127a1e3265f6/research/gilbreath-prime-power-wheel-carried-period-exact-tariff.md) and the [wheel multiplicity ceiling](https://github.com/eliottcassidy2000/each-problem/blob/1e0a4aebd2d1361ffaffbcf8d6221134ea69d64c/gilbreath/terminal-wheel-phase-multiplicity-deletion-bound.md): after splitting into named residue classes, the most crowded subcell can set the true cost even when aggregate averages are satisfied. No global lift follows.
