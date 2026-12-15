# Exact fourth dyadic moment: 17 → 21 → 25

Let Z,W,U,V be the first four power sums of a length-n tape of 2-adic integers. Reserve the word **compatible** for the following necessary conditions (with V interpreted at the requested precision):
```
Z ≡ W ≡ U (mod 2)
V ≡ W−2(Z−U) (mod 8).
```
For exact first three moments, the sharp universal length is **21** when V is requested mod 32, and **25** when it is requested exactly (already sharp mod 64). These are bounds for *unrestricted* tapes, not only for a chart with marked mod-four representatives. A [separate result](https://github.com/eliottcassidy2000/math/commit/9b86c1915b7873e4249bef277194c19422b8461f) gives 17 for V mod 16; the mod-32 threshold and matching example were obtained independently by [Ramanujan](https://github.com/eliottcassidy2000/math/commit/6161a325a3ecb9e2d7eebf5ba6396d3c790df852), and [Shannon's four-pivot chart](https://github.com/eliottcassidy2000/math/commit/1769413789feaac3c26a85180b1ba4873d053449) independently obtains the 25-slot upper bound. The extra lower bound below uses the refined bit, beyond the failure to find a four-color seed.

## Common seed constraints

Write N for the odd count, a for the count in class 2 mod 4, and b for the count in class 3. The odd-count identities and one more termwise identity give
```
N ≡ V (mod 16),     N ≡ W−2(Z−U) (mod 8)
V−2W ≡ −N+8a (mod 32).
```
For the last identity, the four residue classes of z modulo 4 give values 0, −1, 8, −1 for z⁴−2z² modulo 32. At the literal seed r=0,1,2,3 the same values hold modulo 64. The first-three-moment seed conditions are
```
Z ≡ N+2(a+b) (mod 4)
W ≡ N+4a (mod 8)
2U−W ≡ N+12(a+b) (mod 16).
```
Equivalently choose a ≡ (V−2W+N)/8 mod 4 and a+b ≡ (N−(2U−W))/4 mod 4. These formulas make sense for compatible targets and enforce all three seed conditions: parity of the first quotient is (W−N)/4 mod 2 because V≡N mod 16; parity of the second is (Z−N)/2 mod 2 by the odd-count congruence.

## The threshold modulo 32

At n=21 the interval 3≤N≤18 contains one representative of every residue modulo 16. Both parity rails have length at least three, so all four count residues are available. The larger rail has length at least five and can use a strictly interior count in any residue, giving at least three colors. The [table-free three-pivot lift](https://github.com/eliottcassidy2000/math/commit/5b98dfa7e40765a72bbf3325227712563b57e612) moves selected entries only by multiples of 4. It therefore preserves N and a, and once W is restored the fourth moment is correct modulo 32.

At n=20 the compatible packet (Z,W,U,V)=(2,6,4,18 mod 32) would need N=2 or 18. If N=2, the count constraints force a≡1 and b≡3 modulo 4, but b≤2. If N=18, they force a≡3 modulo 4, but a≤2. This exhausts *all* tapes of length 20, hence also all shorter tapes by padding with zeros.

## The full fourth moment

At n=25 choose 5≤N≤20. Now both parity groups can split into two occupied classes with any prescribed count residues: take a and b in 1..4. Mark one entry from each of the four colors. For a move r↦r+4ε the updated parity bits, in the normalized coordinates
`(ΔZ/4, ΔW/8, Δ(2U−W)/16, Δ(V−2W)/32)`,
have column (1,r mod 2,g(r)+1,1_{r≡0 mod4}), where g(r)=(3r²−r)/2 mod 2. The first three rows give the four affine points of the binary square; adding any single-color indicator makes the four columns linearly independent. This solves the first missing bit in all four coordinates simultaneously. With a subsequent step of 2^(3+j) at j≥0, use denominators 2^(3+j), 2^(4+j), 2^(5+j), 2^(6+j) respectively. Modulo 2 the columns are now (1,r mod 2,g(r),1_{r≡2 mod4}); binomial expansion gives the last row from (r³−r)/2. The four columns remain independent at every depth. The resulting four simultaneous limits give the exact fourth moment. Stopping at any finite precision produces ordinary integer entries.

## Why 24 fails even without a prescribed chart

Take the compatible packet (Z,W,U,V)=(4,4,0,52 mod 64). Only N=4 or N=20 are possible. For the literal mod-four seed let the desired four refinement bits be (s,w,j,v), with the normalized coordinates just used in the step of 4. Higher moves cannot change these bits.

* N=4 forces a≡2 and b≡0 mod 4, so b=0 or 4. If b=0, color 3 is absent; the remaining columns force v=j, but the desired bits have v=j+1. If b=4, color 1 is absent; the remaining columns force v=j+w, but the target has w=1 and v=j.
* N=20 forces a≡0 and b≡2 mod 4, so a=0 or 4. If a=0, color 2 is absent; the remaining columns force v=s+w, but the target requires (s,w,v)=(1,0,0). If a=4, color 0 is absent; the last row is zero, but the target requires v=1.

The conflicting bits follow by substituting the literal seed moments `Z₀=N+2(a+b), W₀=N+4a+8b, U₀=N+8a+26b, V₀−2W₀=−N+8a`. Thus even allowing all degenerate two- and three-color seeds cannot realize the target, regardless of higher digits. Padding by zeros again excludes every smaller length.

## Source boundary and crosswalk

This concerns independent **control**, not the ability of an already-admissible outer row to report a value. The [released-packet source audit](https://github.com/eliottcassidy2000/math/commit/0eb2d71893d057221dd61718134a47b6a6ca05d1) leaves a height condition and separate caps for actual shallow slips; 21 and 25 are not claimed source-admissible row sizes. In the arithmetic graphs, the third step uses any triangular subset of the four-color square; the refined fourth bit detects the omitted color, forcing the tetrahedral chart or exposing a named obstruction. This is a relation on four marked comparison classes, not a tournament Hamiltonian count identity.

Archive crosswalk: [divided-jet carry](https://github.com/eliottcassidy2000/abstract-structures/commit/f520c5304bd99d2ab957ec6c452b1606902bb69b) and the [four-marked chart atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/19a294ee018081bb3fc51e7409e5e5ddca170d) distinguish reporting from control; [affine rectangle parity](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d) preserves named exterior directions during a parity quotient; the [Witt problem docket](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc) separates source transport from rank. The [width-eight archive pairing](https://github.com/eliottcassidy2000/numerology/commit/4e53605768bae3571880ba58206ffe78887ad727) is only an independent numeral sighting.

Replay: 512 compatible mod-32 targets, 1,024 refined targets, 300 exact-depth-74 lifts, and sample lifts of both sharp obstruction targets at the next available length.

[Companion replay](../04-computation/roth_unrestricted_dyadic_fourth_moment_sharp_25_20261215.js).
