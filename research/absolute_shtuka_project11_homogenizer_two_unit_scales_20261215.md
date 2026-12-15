# Decoding project 11: two unit scales in one Witt homogenizer

**Source reading**, plus a **proved exact substitution threshold** in the declared local model. This is not a new proof of prime selection, an improvement to the abc bound, or a construction of absolute shtuka.

## Follow the actual pointwise transfer

The [reading edition's UniformTransfer](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ff8c60f8ecdc617f21a4988338937c4d66c74d57/RationalAbc/UniformTransfer.lean) leaves PointwiseTransfer as an explicit input. The original [P.M00169, w126023](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M00169.lean) calls the preliminary selector, then the terminal descent. The [MIT check](https://math.mit.edu/~drew/alpoge-anon-claude/project-11/index.html) concerns the original proof, not the standalone rewrite.

1. **Choose q before the rational lift.** For every relevant stage/factor fix the positive integer value w=u(z), and multiply the excluded integer M by all the w's. The selector chooses q avoiding this product, before the rational numerators, denominator powers and vanishing relations are supplied.
2. **Build a weighted homogeneous point.** The [data constructors in P.M44798](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44798.lean) set H=q^(-I) and X_l=z_l H^(a_l), with a_l the rounded weight. A polynomial of weighted degree at most A becomes homogeneous of degree A after multiplying each monomial by the missing power of H. For factor u with weighted degree A, put L=floor(log_q w) and write q^(I+L+1)=R+wS with 0<=R<w. Its four new coordinates are
   x0=w/q^L, x1=q^L H^A, x2=R/q^(L+1), x3=S/q^(I+1).
   In these names the two new relations are u^hom=x0*x1 and H*x2+x0*x3=1. The marked factor slot is x0, whose numerator is the previously fixed w; the second relation includes the quotient and remainder, not just an arbitrary inverse modulo q.
3. **After the data, choose p; then choose any representative.** [P.M44363](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M44363.lean#L22-L36) has the order q, then inputs, then p, then integral representatives. For p not dividing q, the representative condition determines one residue per coordinate modulo p^n. [P.M36453, ev and w664217](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M36453.lean#L62-L90) evaluates on the first n Witt coefficients of those integers. Integer cast followed by length-n truncation factors through Z/p^n Z. This last universal quantifier is therefore over all lifts of **one** residue point at the selected p, not all residue points and not all primes. [P.M20350, w618697 and w695963](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M20350.lean) chooses such a representative by Bézout, then inducts through the null filtration.
4. **Scale, then divide out the remaining unit.** In [P.M69435, w729798](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M69435.lean#L158-L224), the representative of H has nonzero first coefficient c. Scaling by the Teichmüller lift of c^(-1) makes the first coefficient 1. It does **not** generally make the truncated Witt vector 1. The congruence for each original coordinate gives X_l=z_l H^(a_l) in the common truncated Witt ring. After the Teichmüller rescaling the same identity holds with the normalized H; its full inverse power must then cancel. The proof invokes the inverse of this normalized unit, not merely its first digit.

## Exact boundary for dropping the second unit

Let p be prime, q a different prime, I>=1, g=q^(-I) in Z_p^×, and t=[g mod p] its Teichmüller unit. Work on integer-cast Witt points, using W(F_p)=Z_p and W_n(F_p)=Z/p^n Z. This also compares the same integer-cast points inside the extension field of the source. For a marked coordinate of integer value z and weight a>=0, compare z*g^a (the full q-scaled coordinate) with z*t^a (keeping only the Teichmüller scale).

When a=0 or z=0 there is no discrepancy. Otherwise, writing v_p for valuation and e=Ia, the depth of the first differing coefficient (starting at 0) is exactly

```
D = v_p(z) + d
odd p:       d = v_p(q^(p−1)−1) + v_p(e)
p=2, odd e: d = v_2(q−1)
p=2, even e:d = v_2(q−1) + v_2(q+1) + v_2(e) − 1
```

Thus the replacement works at length n for a tuple iff n is at most the minimum of D over active coordinates. This sharpness is for the **point**, not for the vanishing of each particular polynomial; a polynomial can ignore the first changed coordinate.

Proof: t^a is a unit, so the valuation of the discrepancy is v_p(z)+v_p((g/t)^a−1). For odd p, raising the principal unit (g/t)^a to the prime-to-p power p−1 does not change its distance from 1, and t^(p−1)=1. This leaves v_p(q^(e(p−1))−1); the standard lifting formula gives the result. For p=2 the Teichmüller unit is 1, and the two usual odd/even lifting formulas apply. Equality mod p^n is precisely equality of the first n Witt coefficients of integer-cast values, proving the claimed first position and tuple criterion. The same criterion governs the replacement of the full inverse of the normalized homogenizer by 1.

**Small hostile check.** At p=5, q=2, I=a=z=1, the true inverse is 13 mod 25. The Teichmüller unit of 3 is 18 mod 25. Both reduce to 3, but their second Witt digits differ. Normalizing the full inverse by 18 leaves 16 rather than 1. This is already a discrepancy on one chosen residue point; it does not require changing representatives.

**Finite replay.** For p in {2,3,5,7,11,13,17,19}, q in {2,3,5,7,11,13,17,19,23,29} excluding p, I=1..12, a in {0,1,2,3,4,5,7,8,9,12,16,25}, and z=3*p^s with s=0..3, compute g by modular inversion mod p^12; compute t by raising the least nonnegative residue of g mod p to p^11 mod p^12. Compare min(12,v_p(z*(g^a−t^a))) with min(12,D), interpreting zero discrepancy as infinity. All 41,472 tests agree: 37,984 discrepancies visible at length 12, and 3,488 not visible, including the identical a=0 cases.

## What transfers from the archive

- [Ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): a scalar or residue-level read can hide the extension; here the invisible datum is a principal unit with a measured first visible digit.
- [Same-address Collatz coincidence](https://github.com/eliottcassidy2000/math/blob/6e4b103653b91ab87468b70629dc7b502496b5aa/research/collatz_route_two_place_coincidence_20261215.md): the clock is not the marked action. Here the same distinction is multiplicative, rather than affine: the first return beyond the residue clock comes from a Fermat quotient, delayed by the p-part of the exponent and the valuation of the coordinate.
- [The old 27 itinerary sidecar](../05-knowledge/results/chanpak_lrc_two_edit_ports_20261123/FILLER-COLLATZ-27.md) has the complementary warning: keeping an itinerary across an entire residue class does not preserve the integer endpoint. Here keeping c across a Witt fiber does not preserve the normalized lift.

This decodes one bridge inside the original proof. Across distinct selected primes the thresholds D can differ, and this calculation does not construct a shared comparison carrier or a Frobenius modification across places.
