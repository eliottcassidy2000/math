# Arbitrarily long cold prefixes before a first hot entry: an exact two-arc wheel

The [finite cap-14 first-hot bound](https://github.com/eliottcassidy2000/math/blob/c06b227324a5d80d703b2a1b9150e4f5e68cfa18/research/gilbreath_mixed_ternary_first_hot_entry_and_cold_prefix_20261214.md) cannot be made cap-free by replacing actual consecutive primes with admissible shapes. Here is a family in the same mixed half-unit residue class, with an exact all-prime admission test and no search over candidate starting labels.

Let m≥1 and P>7 be odd. Take 2m+1 full gaps alternating P+1, P−1, starting and ending with P+1, then attach the full gap P−7. All 2m initial absolute half-gap differences equal 1. The last equals 4, so the first hot height is 4 and the next-row front has height 3 after subtracting the baseline. All gaps are positive and even. The full gap cap is P+1.

The label offsets are the two progressions 2jP and 2jP+P+1 (0≤j≤m), and one new offset 2(m+1)P−6. Test only primes p≤2m+3, since there are 2m+3 labels. At 2 the offsets are even. At an odd divisor p of P the residues are 0, 1, −6, which cannot cover p: when p=3 these reduce to 0 and 1. Hence taking P to be the product of all odd primes through 2m+3 gives an admissible first-hot delay of 2m for every m. In particular there is no uniform admissible delay bound independent of the raw cap.

## Exact gate and the price of the alternating ansatz

At an odd p not dividing P scale all residues by the inverse of 2P modulo p. Write L=m+1. If p≤L, the first progression alone is already surjective. Thus the odd primorial through L divides P for **every** admissible example of this form. If p>L, the progressions are two cyclic intervals of length L, starting at 0 and t=(P+1)/(2P) mod p, and the hot offset is z=L−3/P mod p. With t in [0,p−1], the number of holes before adding z is
```
max(0,p−L−t) + max(0,t−L).
```
Indeed the holes are the overlap of two length-(p−L) complementary arcs. There are only two possible overlap pieces, one each way around the circle. If the count is zero, reject. If at least two, accept. If exactly one, accept precisely when z is not that hole. Thus the hot append is a rank-one change in the cover test, not another full progression.

For example the smallest P in this family for 18 cold comparisons (m=9) is 945, not the full odd primorial through 21. The cap is 946, so this example does not improve the exact cap-14 bound. For 6 cold comparisons, P=9 already works (cap 10). At these m the exact minima can be checked by enumerating the positive odd multiples of the forced small primorial, rejecting P≤7, and applying the residue test. For m=1,…,10 the minima are 9,9,9,15,105,315,945,945,945,12705. Direct modular verification of the construction for m≤70 agrees.

The old [signed-row Sierpiński cover packet](https://github.com/eliottcassidy2000/math/blob/ffc42147193fcba06ac9844794e045b3b405e082/research/cauchy_sierpinski_signed_cover_prime_packing_20261213.md) uses primes to **cover** rows. Here covering every starting phase is forbidden, and making the two old progressions collapse onto two residues avoids that cover. This gives an explicit reverse use of the same finite-incidence language. It is still only a result about admissible words. A cap-free exclusion on *actual* consecutive primes would need more than this wheel argument; nothing here bounds the wall at prime 2.
