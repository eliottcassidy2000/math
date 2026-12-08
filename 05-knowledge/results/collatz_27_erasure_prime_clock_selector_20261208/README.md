# The 27 hinge: erasure depth and phase placement are not the same

This continues [the exact two-row Ferrers carry](../zeckendorf_ferrers_ternary_double_carry_20261208/README.md), [the elliptic two-coordinate branch](../elliptic_singer_trefoil_collatz_tower_20261208/README.md), [the 19/37 clocks](../prime_clock_orientation_19_37_20261208/README.md), the [physical tournament selector](../pythagorean_closure_three_prime_switches_20261208/README.md), and the [four-packet Collatz carry](https://github.com/eliottcassidy2000/math/commit/fbbd488fa00c64178afd550876b7a2ff4879e4e1). Use shortcut letters E:x↦x/2 and O:x↦(3x+1)/2. For actual-integer inverse trees see [Applegate–Lagarias](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf).

## What gets erased

Translate y=x+1 for the pure odd word. Then O multiplies y by 3/2. Modulo 27, write y=a+3b+9c. One O loses c, two O's lose b,c, three O's lose all three inputs. The retained pieces can be changed by a unit (division by a power of 2), but remain distinguishable. This is **one axis, three layers**. The elliptic [3] on (Z/27)^2 loses a high digit on each axis in one step, so it has nine preimages already at one step; that is **two axes, one layer each**, not the same map as O².

More generally a fixed word of length L with k odd letters has slope 3^k/2^L. Its image modulo 27 has size 3^max(3−k,0), and each image point has 3^min(k,3) preimages. Modulo 19 or 37 the same slope is a unit, so no digit is erased. In their base-two logs its exponents are 13k−L mod18 and 26k−L mod36. Pure O has period 3 mod19 and 36 mod37 (except for its fixed center). Thus O³ locks the entire mod-27 input and resets 19, but it is still an order-12 rotation about −1 mod37. These are fixed-word statements, not statements about the number of positive-integer predecessors.

## A sharp distinction: three odd letters erase all the digits, but four are needed to set all the phases

If the odd letters lie at zero-based positions t₁<⋯<t_k in a word of length L, then

    2^L W(x) = 3^k x + Σ_(i=1..k) 3^(k−i) 2^t_i.

At any one length L, changing positions changes only the intercept; the prime slopes are fixed. Put U=<2> modulo the odd modulus under discussion. The maximal possible intercept set with k odd letters is S_k=3S_(k−1)+U with S_0={0}. A single 36-position block per odd letter realizes every choice in this product (2 has order 36 on modulus 19·37·27). This removes ordering of the exponents as a restriction without making any word legal at a preassigned integer.

| Odd letters k | Intercepts mod 19·37 | Intercepts mod 19·37·27 | Prime pairs per unit ternary intercept |
|---:|---:|---:|---:|
| 1 | 36 | 36 | 2 |
| 2 | 594 | 1170 | 65 |
| 3 | 703 | 12060 | 670 |
| 4 | 703 | 12654 | 703 |

The mod-27 intercepts are units since the last odd term is a power of two and all earlier terms are multiples of three. Each of the 18 unit rows has the same occupancy because multiplying by 2 permutes U and each S_k, and acts transitively on those rows. The third odd letter is enough to program either prime address independently; it is also enough to forget the source mod27. **But once its output mod27 is prescribed, 33 of the 703 prime pairs are still missing.** The fourth odd letter fills those holes without erasing an additional input digit mod27.

There is a shorter sharp certificate. Let S_(L,k) store the possible numerator intercepts with k odd letters among the first L positions. Appending one letter gives

    S_(L,k) = S_(L−1,k) ∪ (3S_(L−1,k−1)+2^(L−1)).

The exact replay finds first complete length **35** for three odd letters programming both prime clocks (at 34 it reaches 701), and **44** for four odd letters programming both clocks and every unit mod27 landing (at 43 it reaches 12652 of 12654). Multiplication by 2^(-L) and the fixed starting term do not change these cardinalities; at k≥3 the starting term vanishes mod27. Every chosen finite word has its own legal dyadic cylinder; CRT lets one choose a positive start in that cylinder even with all the starting odd-register values prescribed. It does not let one choose the word at an already prescribed positive integer.

## The integer 27 and the 63 merge: a ninefold difference in precision

The familiar first meetings at 182 use words OOEOOOOOEO from 27 (10 steps, eight odd) and OOOOOOEE from 63 (eight steps, six odd). Their legal positive starting cylinders have complete images

    27 + 1024u ↦ 182 + 3⁸u,
    63 + 256v  ↦ 182 + 3⁶v,    u,v≥0.

Thus the second landing progression is nine times finer. Equality holds exactly when v=9u; the old 63+2304u partner is forced, not merely sufficient. The low register mod27 sees both as the same landing and misses these two extra digits of alignment. On the shared image progression, 3⁸ is a unit mod19·37, so either pair of prime residues can still be prescribed by choosing u mod703. The common exact landings for each requested prime pair then repeat every 3⁸·703. This compares two actual integer branches, unlike the finite erasure cardinality which is for a single fixed word.

The distinction for the tournament selector is useful: the physical 73/77 switches can program the two primes and the ternary address without erasing a running count. In the Collatz model those addresses can also be reached, but complete placement costs more odd letters than digit erasure. That is an explicit example where a third register acts as a constraint on the available two-prime phases rather than as an independent output of an already surjective two-clock machine.

Run replay.js for the exact tables and minimal-length receipts.
