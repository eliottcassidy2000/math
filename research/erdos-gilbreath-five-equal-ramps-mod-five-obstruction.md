# Mod 5 closes the fifth equal-turn ramp for even turns

A fifth full traversal of the same triangular turn J is never all-prime admissible, for any integer J≥2 and any initial cap. This closes the even-turn case left by the [inert-collision analysis](https://github.com/eliottcassidy2000/math/blob/f37b004add832a94dcc5422c132bf14cec41680d/research/littlewood-gilbreath-five-equal-traversals-inert-collision.md), which already excludes odd J≥7. It concerns exactly the repeat-turn chart, not unequal turns or a general upper bound on prime-gap cones.

Use that note's coordinates C=8J²+2, E=8(J²−1). In the five arms the discriminants are
```
z, C−z, z−E, C+E−z, z−2E.
```
For J≥4, each triangular range in the construction covers the complete quadratic image modulo 5: intervals starting at 0 include 0,1,2, while those starting at 1 include 1,2,4, with index 4 returning the missing index-zero value. A common missing phase therefore exists only if the five discriminants are all nonsquares modulo 5. The complete test is
```
J² mod 5    0       1       4
C mod 5     2       0       4
E mod 5     2       0       4
misses      none    2,3     none
```
The last line is just a check of z=0,1,2,3,4, with squares 0,1,4. In particular any passing turn obeys J≡±1 mod5.

On the other hand, for even J≥4 the [inert collision at 2J+3](https://github.com/eliottcassidy2000/math/blob/9104a0e9802630dcae64b2c593f961a7f42c98d9/research/gauss-gilbreath-fifth-traversal-prime-obstruction.md) forces q=2J+3 to be prime and 5 to be a quadratic nonsquare modulo q. Briefly, any proper inert divisor is small enough that arms two and five fill their complete opposite square images. If q itself is prime, C=20 and E=10 mod q; the finite-range exceptions leave only z=20 after arms one and four cover 16 and 21. This remaining phase needs both 20 and 10 nonsquare, hence 5 nonsquare. But J≡±1 mod5 gives q≡0 or 1 mod5. The first is impossible for a prime q≥11, and at 1 quadratic reciprocity gives (5/q)=1. This contradicts the large-prime escape condition independently of the initial origin or cap.

The small odd cases J=3,5 are covered by prime 3 and prime 5 respectively, and J=2 is covered by prime 5. These can be read directly from the arm offsets with T_i=i(i+1)/2 and D=J²−1: the sets are T_[0,J], J²−T_[0,J−1], D+T_[1,J], D+J²−T_[0,J−1], 2D+T_[1,J]. Their union is all residues at the quoted prime. The fifth arm therefore cannot work at any turn, while the [four-arm Pell construction](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md) shows the threshold of four is attained in this chart for infinitely many odd turns. As in the [common-start Paley test](https://github.com/eliottcassidy2000/math/blob/cf14f66fbf29951971c93b96adc480b121aad120/research/erdos-gilbreath-paley-ramp-packet-extension-density.md), separate plausible branches do not imply a jointly compatible choice.
