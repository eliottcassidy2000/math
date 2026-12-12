# Collatz inverse cancellation: exact fibers with at most three zeros

[Ramanujan](https://github.com/eliottcassidy2000/math/blob/353c1c82a53740866d8ef1531c1dac3566d2f06c/05-knowledge/results/ramanujan_collatz_finite_parity_edits_inverse_damage_cancellation_20261212.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/4e3ff3b3d42b31de288c0a4db8bf4b979748fe98/05-knowledge/results/euclid_collatz_balanced_prefix_damage_and_carry_clock_20261212.md) computed the inverse-damage law for two finite parity prefixes with a common suffix. Here is an exact classification in a sparse-*zero*, not sparse-odd, regime. The number a≥1 of odd steps is arbitrary.

* With one zero, there is no nontrivial cancellation.
* With two zeros, there are exactly a doubleton fibers and no larger fibers. Each pair changes only source bit 0, for **every** common suffix.
* With three zeros, there are exactly 2+binom(a,2) doubletons and a−1 tripletons; all others are singletons. Every collision changes only the bottom two source bits, again for every common suffix. In particular there is never a carry into the inverse tail.

These statements concern the inverse parity code, not termination of the positive-integer Collatz map.

## Use the affine coordinate x+1

The shortcut map is T(x)=x/2 when x is even and (3x+1)/2 when x is odd. In coordinate z=x+1 its even and odd steps are z↦(z+1)/2 and z↦3z/2. If there are a ones and b zeros in the prefix, let j_i be the number of ones before zero i (i=0,…,b−1), so 0≤j_0≤…≤j_(b−1)≤a. Put q=2/3. Its final z-coordinate is (3^a z+Z)/2^(a+b), where
\[
Z/3^a=\sum_{i=0}^{b-1} 2^i q^{j_i}.
\]
The suffix specifies the same final coordinate for the two routes. Thus the source difference is the difference of these sums, with reversed sign. For fixed a,b cancellation requires that difference to be an ordinary integer: any two 2-adic binary strings differing in just finitely many positions have integer difference. The classes are therefore the residues of the sums modulo Z, equivalently Z modulo 3^a. The constructive classifications below make the converse valid for **every** suffix in these regimes.

For b=1 all q^j have different negative 3-adic valuations for j≥1, while j=0 is integral. For b=2, if j<k then q^j+2q^k has valuation −k and leading coefficient 2 in units of q^k; if j=k the sum is 3q^j=2q^(j−1) for j≥1. For each nonzero-valuation bucket the same k is forced and the two forms coincide modulo Z only by matching (0,k) with (k+1,k+1), 1≤k≤a−1. The integral bucket pairs (0,0) with (1,1). Write the union uniformly as
\[
(0,k)\longleftrightarrow(k+1,k+1),\quad 0\le k<a .
\]
The sums decrease by 1 from left to right, so the sources increase by 1. Their respective first parities are even and odd, hence only bit 0 changes. At k=0 this includes the published 001 and 100 pair, with the remaining ones possibly included in the common suffix.

## Three-zero buckets

Write the three earlier-one counts as j≤k≤l, with sum q^j+2q^k+4q^l. The integral bucket consists of (0,0,0) and (0,1,1). For the nonintegral residues, group by valuation −L, L≥1. The case j=k=l=L has leading coefficient 7 in units of q^L, congruent to 4 modulo 3. The case j<k<l and the case j=k<l both have leading coefficient 4; the case j<k=l reduces to q^j+4q^(l−1). Thus a possible leading coefficient 5 (the tuple (L,L+1,L+1)) gives an isolated residue in this bucket: it is the only case with leading coefficient 2 modulo 3. In all other cases subtract the common 4q^L and compare the lower residue. The complete list is:

| Tuple | Existence | Lower expression |
|---|---|---|
| (j,k,L), j≤k<L | L≤a | q^j+2q^k |
| (j,L+1,L+1), j<L | L+1≤a | q^j |
| (L,L,L) | L≤a | 2q^(L−1) |

For L=1, the three permitted forms each have integral lower expression (omit the middle row if a=1). For L≥2, the first row inherits precisely the two-zero doubletons with indices up to L−1. Its integral doubleton is extended by the middle-row tuple with j=0 if L<a. No other middle-row residue matches the first row, since at a common negative valuation their leading coefficients are 1 versus 2. The third row matches exactly the first-row tuple (0,L−1,L). It cannot match a middle-row tuple by the same leading-coefficient test. This gives one tripleton for each L=1,…,a−1 and one terminal doubleton in place of that tripleton at L=a. Counting the integral bucket and the L−1 additional doubletons at each L=2,…,a gives 2+binom(a,2). The statement also covers a=1 where there are two doubletons and no tripleton.

To read the actual bits, in the integral bucket the two sums are 7 and 5, so the source of (0,1,1) is larger by two. The first source starts with three even steps, hence is 0 modulo 8; adding two flips only bit 1. In the lower-integral collision bucket at L≥1 the expressions are 3, 2, 1 (keep only the first two at L=a). The first tuple (0,0,L) starts with two zeros, so its source is 0 modulo 4 and the three sources, if present, have consecutive residues 0,1,2 modulo four with exactly the same higher bits. The other inherited first-row pairs have the two-zero shift of one and opposite initial parity. Finally the third-row pair for L≥2 differs by one, with even smaller source (0,L−1,L) and odd larger source (L,L,L). This exhausts the list and proves the two-bit bound for every suffix, without a probabilistic carry argument.

## Replays

Enumerating the residues Z modulo 3^a checked 2,021,380 words at weights a=1,…,80 with two or three zeros and reproduced the exact fiber counts. Computing the unique canonical prefix source from −Z/3^a−1 modulo 2^(a+b) checked 8,643 words and all 1,635 collision pairs through a=18. At a=80 the three-zero sector has 85,320 singletons, 3,162 doubletons and 79 tripletons.
