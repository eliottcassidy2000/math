# The shared Gilbreath wheel has a sharp half-retention jump

Extend [Euclid's shared-phase 3/4 threshold](https://github.com/eliottcassidy2000/math/blob/4bc8785168ab7e45c1211a38222c93b37d420e45/research/euclid-gilbreath-shared-phase-three-quarter-threshold.md), in the same modular model and normalization. If at least a fixed fraction α of the 4^n balanced input tapes must survive, then
    1/2 < α ≤ 9/16:   log W_n(α) = (35/3 + o(1)) n,
    3/8 < α ≤ 1/2:    log W_n(α) = (10 + o(1)) n.
This uses one shared wheel phase, not actual consecutive-prime realization.

## A collision only affects finitely many large primes

Any fixed positive retained fraction allows at most O_α(1) restricted packets, since each costs a factor of at most 3/4. Target the residue of a prime omitted from the all-input wheel. If that residue touches any unchanged packet, any public padding or a site present in all allowed types of a changed packet, then the proposed restriction is insufficient. More precisely every variable occurrence must have its input type in the forbidden set for its packet. There are only O_α(1) candidate positions among the changed packets. When p>n, two distinct such positions collide modulo p only for O_α(1) primes over the entire tape: each position difference has size O(n) and has at most one prime factor exceeding n for sufficiently large n. Thus, except for O(log n) cost, an omitted prime needs a residue hit at exactly one distinct position of the full union. A single position can, of course, forbid multiple types. The anchors force primes p≤n coprime to 30, as in the earlier proof.

For 1/2<α≤9/16, at most two single-type restrictions are possible and no double restriction is possible. The single-type sweep saves only the (40/3,15) tail in classes 11 and 19 mod 30. Both can be saved using distinct packets: choose type 01 at normalized ordinate 30j/n=80/3 for class 11, and at ordinate 40/3 for class 19. The surviving fraction is 9/16. The total saving is 2·(15−40/3)/8=5/12, giving 35/3.

## Half retention unlocks more residue classes

For 3/8<α≤1/2, any double restriction must be alone. Any collection of single restrictions still cannot save more than 5/12 in the exponent, so compare the six possible forbidden pairs. The type masks come directly from the three-block packet. Among two-type offsets they are:
    {10,11}: 1
    {00,11}: 5
    {00,10}: 11,16,21
    {01,11}: 15,20,23.
The other eligible offsets are the singletons 6 (10), 7 and 12 (01). Use precisely the same open-region test and rounding bounds as Euclid, but sweep every position whose mask is contained in the forbidden pair. The three pairs other than {01,11} with two-type offsets have a total available length at most 12 across all classes (before dividing by eight); the pairs without a two-type offset can only use the rare-offset sweep. In particular none attains the saving of {01,11}.

For {01,11}, write Y=30j/n and t=p/n. The open region table is as follows, with each row giving the lower and upper bound on Y and the t range. Multiple entries in a row are alternatives.

| Class mod 30 | Offset | Allowed Y | Range of t |
|---|---:|---|---|
| 1 | 15,20 | 30−t < Y < 2t | 10<t<40/3 |
| 1 | 23 | 40−2t < Y < 2t | 10<t<40/3 |
| 7 | 15,20 | 40−4t < Y < t | 8<t<10 |
| 11 | 15 | 40−3t < Y < 2t; 30−2t < Y < 2t | 8<t<10; 10<t<15 |
| 11 | 20 | 30−t < Y < 2t | 10<t<15 |
| 11 | 23 | 40−2t < Y < t | 40/3<t<15 |
| 11 | 7 | 40−t < Y < 2t | 40/3<t<15 |
| 17 | 15 | 40−4t < Y < t | 8<t<10 |
| 19 | 15 | 40−2t < Y < 2t | 10<t<15 |
| 19 | 20,7 | 40−2t < Y < t | 40/3<t<15 |
| 19 | 23 | 30−t < Y < 2t | 10<t<15 |
| 29 | 23 | 40−3t < Y < 2t; 30−2t < Y < 2t | 8<t<10; 10<t<40/3 |

Here is a quick upper check on this sweep. For Y≤10, classes 1 and 19 have zero length, classes 7 and 17 have length at most two each, and classes 11 and 29 have length at most 5 and 10/3 respectively. For 10≤Y≤16, classes 7 and 17 vanish; upper bounds on lengths for 1, 11, 19, 29 are respectively 4/3, 7, 3, 16/3, totaling 50/3. For 16≤Y≤20 the lower t cutoffs are exactly 20−Y/2, Y/2, 20−Y/2, Y/2 in those four classes, respectively. Their total length is 50/3. For Y≥20 each nonempty range in those same classes is contained in t≥Y/2≥10, so their total length is at most 50/3, and again classes 7 and 17 vanish. Choose, for instance, Y=18 and forbid {01,11} in that one packet. This attains total length 50/3 up to rounding.

For comparison, the {00,11} alternative has positions only in classes 1,11,17,19, with maximal class lengths 10/3,5,2,5/3, totaling 12. The {00,10} alternative uses only classes 11 and 19 above 40/3; offset 1 never gives an open region. Those observations justify the other-pair upper bounds without optimizing shared ordinates.

The prime-number theorem in the eight reduced residue classes mod 30 converts the total length 50/3 into saving 25/12 per packet. Subtracting from the all-input rate 145/12 gives 10. The forbidden pair leaves exactly half of all tapes. Boundaries have the O(log n) rounding cost from the earlier sweep and the finite collision estimate above adds only O_α(log n).
