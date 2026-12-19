# Clearing accidental primes makes arbitrary-order wheel ties permanent

The [twisted colored-cycle construction](https://github.com/eliottcassidy2000/math/blob/71805a923d531f68110fea20e47fc3e7392a2281/research/gilbreath-wheel-pure-order-ties-by-twisted-colored-cycles.md) and [Weil's sheet-lift replay](https://github.com/eliottcassidy2000/math/blob/80dbd73b42afc0df11689fff3edd66ad2227c642/research/weil-prime-wheel-cycle-lifts-isolate-arbitrary-order.md) prescribe collisions through a finite horizon. A one-time dilation removes the horizon. For every k≥3 there are fixed integer boards whose factorial-moment scores agree at every order except k, and whose completely guarded fractions differ at every cutoff after the last designated prime.

**Clearing lemma.** Start with two finite boards with one common mark at zero and a set D of designated primes. Let Q be the product of all primes outside D dividing any nonzero within-board difference, including differences from the mark, in either board. Multiply both boards by Q. At designated primes Q is a unit and therefore preserves the entire residue partition. At primes dividing Q every hole is in the mark's residue, so a mark-safe phase never guards any hole. At any remaining prime all offsets are distinct: an unexpected collision would make p divide Q times an original difference. Thus such a prime simply multiplies the degree-j subset-survival score by 1−j/(p−1), the same factor in both boards.

**Fix the two-sheet cycle once and for all.** Choose k designated primes p_i>2k. Realize the two colored matching systems on 2k holes (two k-cycles versus a single sheet-twisted 2k-cycle) by CRT at the designated primes, using nonzero residue labels. Positive representatives can be made distinct by adding multiples of the CRT modulus. Clear the undesignated primes using the lemma. This only enlarges the offsets once.

Until all the designated primes enter, the active diagrams are isomorphic: cutting an interface lets the sheets be relabeled to erase the twist. At and after the last designated prime, their designated-only count polynomials differ by 2(z−1)^k/product_i(p_i−1), with orientation as in the cited construction. Thus the full-wheel difference at cutoff B is
```
  2 (z−1)^k / product_i(p_i−1)
     * product_{p≤B, p not in D, p not dividing Q} (1−k/(p−1)).
```
Every product factor is positive, because a prime with distinct offsets satisfies p≥2k+1. Setting z=0 proves the nonzero complete-fence difference. Its leading order in the exact Mertens product is k: the ratio between the generic product and that product to the k-th power converges to a positive constant, using 1+O_k(p^−2) outside the finite exceptional set.

This is a fixed unrestricted integer construction. The offsets may be very large, the dilation need not preserve any prescribed gap tape, and it asserts no actual consecutive-prime occurrences.
