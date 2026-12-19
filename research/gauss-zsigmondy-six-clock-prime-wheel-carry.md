# Zsigmondy's sixth return and the marked prime-wheel carry

## The sixth clock has an inherited part and a depth part

In [Zsigmondy's exceptional base-2 step](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_nTH_CYCLOTOMIC_POLYNOMIAL.pdf#page=2), 2^6−1=63=3²·7 has no new prime: the orders at 3 and 7 are only 2 and 3. Their joint clock modulo 21 nevertheless has order 6. The extra cyclotomic factor is Φ₆(2)=3; it adds a digit to the old 3-lane, and ord₉(2)=6. This distinction between a single new prime and a joint or deeper witness was already made in the [nested return-clock archive](https://github.com/eliottcassidy2000/math/commit/c56400831a61f1c0b3bd98d9996842f88302f24b).

Here is an explicit carry chart tying it to the [outer S₆ pairing](https://github.com/eliottcassidy2000/math/commit/625d5922b8a4c597c0ef30eeb6d07102aa2af2f2). Label the six exponents i by (i mod 2, i mod 3). The second coordinate can be read from the old 7-lane or from the new digit of the old 3-lane, since
```
(2^(2i)−1)/3 = (4^i−1)/3 ≡ i (mod 3).
```
Forgetting parity leaves a matching of three pairs. A fiber-preserving orientation change has form (ε,j) ↦ (ε+f(j),j). The marked step is (ε,j) ↦ (ε+1,j+1). The two moves commute precisely when f(j+1)=f(j) at all three seams, so only the simultaneous flip survives. Every nonconstant choice fails at exactly two seams. Two independent comparisons of pair orientations restore the marked clock. Here the obstruction is the mismatch of two conjugate actions on labels, not a new prime or a loss of orbit length.

## A physical carry on the wheel, not just the shared number six

Use the [paired consecutive-prime witness and right-hand control](https://github.com/eliottcassidy2000/math/commit/afb4b1a7b444dddc729e81d663b09b88efc0a27f). Its host shape is A=(0,2,12,14,18,20,24); the allowed 2,3-wheel offsets are x=6u+2ε, ε=0,1. Keep the old pair (6,8) marked. If exactly 2k holes are added by introducing one new endpoint with no intervening new prime, k≥1, pair the holes successively along the wheel outward from the host. Then:

* On the left every new pair has equal u on both rails, so its carry u(ε=0)−u(ε=1) is 0.
* On the right every new pair crosses a block boundary, so its carry is +1.

Indeed to the left the holes start −4,−6,−10,−12,…, while to the right they start 26,30,32,36,…. Pairing every two consecutive holes proves the result for every k. One named pair suffices to read the side, even just modulo 3. This does not identify that carry with Gilbreath's integer toll; it restores the side forgotten by the hole count.

The full six-hole case k=2 shows the **depth** effect separately. The unpaid left matching consists of (−12,−10),(−6,−4),(6,8), whose ε=0 phase labels u are −2,−1,1. Modulo 3 two labels coincide; modulo 9 all three are distinct. In the paid right case the pairs are (6,8),(26,30),(32,36), with ε=0 labels 1,5,6, already distinct modulo 3. Thus determining the carry needs only one digit, but recovering the physical left addresses among these three needs the next digit. This is an exact parallel to repairing a missing local address by increased precision. It is not the same order-lifting theorem as Zsigmondy's.

## Exact apex at every even-width single-end extension of this host

The new half-gap is 3k+2 on the left and 3k+1 on the right. The old half-gap row (1,5,1,2,1,2) has apex 3. The comparison against the new left child is the path of five successive absolute subtractions with tolls (1,4,0,3,0). For the new right child the tolls are (2,1,0,0,3); obtain these by folding the appropriate five old half-gaps from the far end. For k≥2 the starting values are at least the respective total tolls 8 and 6. So these child heights are exactly 3k−6 and 3k−5, giving full apices |3k−9| on the left and |3k−8| on the right. At k=1 direct evaluation gives full apices 0 and 1 respectively.

In particular two different genuine left blocks give the same visible return 3:
```
first prime 18,540,463 : k=2, sibling 0, old height 3 survives untouched;
first prime 33,437,641 : k=4, sibling 6, the old height 3 loses and a new 3 appears.
```
The latter block is (33437641,33437669,33437671,33437681,33437683,33437687,33437689,33437693). The two sides of the fold share the same output, but their larger parent is different. This is the arithmetic counterpart of requiring a named lift of a return rather than just observing its period or its final label.

A sieve below 100,000,000 finds 13 occurrences of the host with one neighboring prime available on both sides. First witnesses for k=1…6 in that range appear at L1 4,977,409, L2 18,540,463, L3 5,436,247, L4 33,437,641, R1 38,903,549, R2 5,436,269, R3 79,143,749 (for right witnesses the first prime is the first prime of A). The absence of other cases in this scan is finite only. Neither the matching comparison nor this one-host calculation excludes the general Gilbreath six-to-two ancestry.
