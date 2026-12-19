# A ternary register freezes all Vieta moves on the pinned cube chart

[Hadamard's positive FCC Pell packets](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) show that the coordinate-plane Pythagorean branches can all fail at the same root, without eliminating a positive four-slot packet. The stronger obstruction below couples that result with the [Vieta move graph](https://github.com/eliottcassidy2000/math/commit/6a3e94d3418cee5a622f99d41854da096e78b2d0) and [Shannon's local FCC image](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-pollock-fcc-hadamard-markoff-local-image.md). Our [bounded fifth-slot cover](https://github.com/eliottcassidy2000/math/blob/717819886d9c9254d2e6900718f471588353d70c/research/hardy-pollock-solid-pythagorean-five-slot-local-cover.md) is a different scheme: it requires a bounded but selectable singleton, not the singleton pinned to m, and uses the common solid sublattice. The odd image mechanism in that earlier note overlaps Shannon's prior FCC analysis; the exact finite-field multiplicity formula and common-sublattice patch are separate.

Put F(u)=(u³−u)/6. The fifth shifted index is m; the four companions are m plus the signed half-sums of X,Y,Z with an even number of minus signs. Their average is also m, and X+Y+Z is even. Asking for the five values to sum to m³ is exactly
```
m(X²+Y²+Z²)+XYZ = A = m(m²+5)/3.
```

## All three moves fail even without the positivity requirement

If s=v₃(m)≥1, then v₃(A)=s−1 and the square term is divisible by 3ˢ. Therefore XYZ is nonzero and
```
v₃(X)+v₃(Y)+v₃(Z)=s−1.
```
This prohibits every zero-coordinate plane, but also prohibits **every integral Vieta move**: replacing Z by the second root would give Z′=−Z−XY/m. The numerator XY has valuation at most s−1, so the replacement is not even 3-adically integral. The same holds on the other two axes. The positive integral move graph on this target is edgeless, even when m is a composite power or a center admitting branching for other targets. The statement is about coordinate Vieta moves, not arbitrary linear transformations or changing the center or singleton.

## Exact count and interpretation

For k≥s and every ordered triple of nonnegative valuations a+b+c=s−1, exactly 4·3^(2k−2) solutions modulo 3^k have that valuation triple. Indeed choose X,Y with valuations a,b and divide the equation in Z by 3^(a+b). The derivative in Z is a unit everywhere, and the equation reduces to a nonzero multiple of Z modulo 3. It has one root modulo 3^(k−a−b); the root has valuation c because both mX²+mY² and mZ² have valuation at least s before dividing, while A has exact valuation s−1. The root gives 3^(a+b) distinct Z residues mod 3^k. Multiplying by 2·3^(k−a−1) choices of X and 2·3^(k−b−1) of Y proves the count. Not imposing FCC parity here loses nothing locally at 3: every triple modulo 3^k admits a lift with even sum by adding 3^k to one coordinate.

Thus the normalized count (divide by 3^(2k)) is (4/9) binomial(s+1,2), and every ordered allocation of the s−1 factors is equally represented in the local count. No such allocation supplies the s factors needed by even one move. For the published root-75 packet, s=1 and all three coordinates are units; this continues along its entire Pell orbit. Replay: 3,888 solutions among exhaustive triple tests mod 27 at centers 3, 9, 21, 27, 75; exact verification of the first 20 Pell points. Neither the counts nor the isolated Pell packets give a global Pollock representation theorem.
