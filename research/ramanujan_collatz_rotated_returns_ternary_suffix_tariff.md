# Rotated Collatz returns share an exact ternary suffix, but do not pay twice

Combine the [dyadic rotation gate](https://github.com/eliottcassidy2000/math/blob/c00474cfe1353935dba620dad98edbeecfde31f9/research/ramanujan_collatz_rotation_survivor_dyadic_displacement_gate.md) with the [two-ended broken Fibonacci decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/f50d62dd46fc85902d9420d5badc54cce7e4c21f/concepts/same-address-descent/collatz-broken-fibonacci-seams-two-ended-residue-decoder.md). A rotation of a word observed on one orbit imposes both a dyadic address and a transported ternary congruence, but the latter is only partly independent.

On either signed shortcut rail, let y=T^k(x) with Δ=y−x nonzero. For a passing rotation cut j (that is, 2^j|Δ), the first j letters at x and y agree, with o_j odd letters. Set x_j=T^j(x), y_j=T^j(y). The common prefix gives
```
y_j−x_j = 3^o_j Δ / 2^j
v₂(y_j−x_j) = v₂(Δ)−j
v₃(y_j−x_j) = v₃(Δ)+o_j.
```
Thus they **automatically** share o_j low ternary digits, and agree for exactly o_j+v₃(Δ) digits. The shared base-3 digits here are low-order congruence digits, not leading digits. The corresponding signed table labels multiply the difference by ±4, so the ternary valuation is unchanged.

## Exact cost of asking for more digits

Fix the original k-word with at least one odd symbol. Its admissible starts have the form x=x₀+2^k t and Δ=Δ₀+(3^o−2^k)t. The slope in t is prime to both 2 and 3. Therefore a cut j and a demand for e shared ternary digits there impose exactly **one** class of starting heights modulo
```
2^(k+j) * 3^max(0,e−o_j).
```
For multiple named cuts j_i with demands e_i, the modulus is
```
2^(k+max_i j_i) * 3^max_i(0,e_i−o_(j_i)).
```
Indeed all extra demands constrain the same Δ; they are nested primewise and combine by CRT only across primes. There is no product across cuts. Every permitted class has infinitely many positive finite starts on either rail. For a displacement window of length L on a nonrepeating orbit, the joint test immediately rules the word out if 2^max_i j_i * 3^max_i(0,e_i−o_(j_i))>L.

For an all-even word, the ternary slope 1−2^k in the t variable can have 3-adic valuation; the general rule then is the linear congruence itself, not the unit-slope modulus above.

## What the decoder can legitimately spend

The automatic digits encode the common itinerary after moving both cuts, and cannot be counted as a new independent bank of information about the previous differences. Any *extra* shared digits beyond the common prefix do impose the exact ternary cost just computed. If both repaired carriers are supplied and aligned as required by the broken-gap decoder, they can certify agreement of a suffix in its coordinates. This does not give a return-density bound without first furnishing pairs of overlapping rotated windows on one fixed orbit and keeping the repaired carriers aligned. In particular this is not independence of leading digits and parity.

Exact replay: 80,322 passing cuts through lag 14 across both rails, checking both prime valuations with integers.
