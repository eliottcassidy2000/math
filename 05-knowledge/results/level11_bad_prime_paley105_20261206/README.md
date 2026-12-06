# Level 11 has a genuine five-to-seven action, but not on the 105 paths

This follows [the two twenties at the good prime 3](../twenty_points_and_twenty_moves_20261206/README.md) and [the six signed modulus-40 clocks](../aliquot_reflection_six_golden_rails_20261206/README.md). The new link works at the **bad prime 11**. It concerns actions on torsion directions, not an inference from elliptic-curve rank or from a Hamiltonian count.

## 1. A local action of order 105 with a literal Paley quotient

For [E=11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3#local_data), the minimal discriminant is −11 and the reduction at 11 is split multiplicative of type I_1. Equivalently the reduced equation has split nodal tangents at (8,5). Its [Tate parameter](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf) q has 11-adic valuation one. In Tate uniformization the classes of a primitive root ζ_35 and q^(1/35) form a basis of geometric E[35]. The local Galois matrices in this basis therefore have the form
    [[d,b],[0,1]] mod 35.
Arithmetic Frobenius acts on ζ_35 with d=11, of order three mod 35: 11²=16, 11³=1 there. Inertia fixes ζ_35 and attains all b: over the maximal unramified field the valuation of q is still one, so adjoining q^(1/35) is totally ramified of degree 35 (Eisenstein). Inertia adjustment can choose a Frobenius lift with b=0. This calculation gives the exact image
    C_35 ⋊ <11> = C_5 × (C_7 ⋊ C_3),   order 105.
It is a **local** image at 11, not the full global E[35] image.

On the finite projective charts the local image is translation C5 at 5, and the affine maps x→ax+b with a in {1,2,4} at 7. The latter is precisely the [Paley-7 Borel in THM-4553](../../../01-canon/theorems/THM-4553-the-point-stripping-ladder-psl27-borel-torus-and-the-collatz-frobenius.md). It preserves both cyclic Fano systems; the replay checks all 21 moves. With the fixed origin chosen, the Frobenius multiplier is 4, the inverse of the theorem's multiplier 2 on the old positive Collatz trivial-cycle labels {1,2,4}. This is a transport of that labeled symmetry and not of all integer Collatz arrows. The fixed point at infinity is part of the torsion chart. Across both primes the 48 pairs of projective directions decompose into four orbits of sizes 1,5,7,35, distinguished by which infinities are used. On the open 35 labels, 105 is 35 states times three stabilizing moves.

## 2. Why the coincident 105-path board cannot inherit this move group

The [seven-site switch of mask 10](../signed_frieze_cut_necklaces_20261206/README.md) has 105 paths, but it is rigid. Its score-4 vertices 0,2,4 form a transitive triple; its score-2 vertices 1,3,6 also form a transitive triple; and vertex 5 of score 3 is unique. An automorphism must fix each triple pointwise and fix vertex 5. Thus no nontrivial part of the local group acts on its paths via vertex relabelings of that fixed tournament. Arbitrary abstract permutations of the path set are not an inheritance of the graph's moves.

The actual local quotient instead acts on the Paley tournament, whose height is 189 and whose automorphism group has order 21. Thus it has nine fixed-spine tilings. On Paley Hamiltonian paths the induced local action loses its order-five factor, and the remaining action is free because an automorphism fixing an ordered spanning path fixes every vertex. The replay independently exhausts 7! vertex permutations to check both counts and both automorphism groups. This is an operational distinction between **105 moves**, **35 joint finite labels**, and **105 paths in an unrelated rigid board**.

## 3. The good prime 3 does not have the required fixed direction at 7

At 3 the characteristic polynomial of Frobenius is X²+X+3. Its reduction mod 7 is irreducible (discriminant 3 is nonsquare). A root α in F49 has norm 3, of order six in F7^×. Since α^8 has this order and α lies in a cyclic group of order 48, α has order 48. Modulo the F7 scalars it is an eight-cycle on P¹(F7). Cubing to read over F27 retains the eight-cycle, so no projective direction can be marked as invariant infinity there. On nonzero 7-torsion vectors modulo ±, the cube has three eight-cycles. On the combined projective directions at 5 and 7, the cube has six eight-cycles: the mod-5 type is 1+1+4, while the mod-7 factor is one eight-cycle. Neither six-cycle count is an assertion about integer Collatz or the odd mod-40 clock.

## 4. The genuine good-prime origin of the mod-40 sign

The rational 5-point makes the global mod-5 matrices [[1,b],[0,d]]. Inertia at 11 supplies all b and the global cyclotomic determinant all d∈F5^×, so the image has order 20. The action on the five finite projective labels is x→(x+b)/d. The quadratic subfield Q(√5) of the fifth cyclotomic field supplies the sign character of d. Pair the five labels with the two choices of √5; a sheet of the odd mod-40 chart is exactly this ten-point action with coordinates (m mod 5, χ_4(m)). In a Frobenius-fixed finite-origin gauge at 3, inverse arithmetic Frobenius thus multiplies the coordinate by 3 and flips the sign. This identifies the CRT lift and the arithmetic operation. It does not identify that two-sheet set with the twenty rational points over F27: any such identification carrying a commuting action of base-field Frobenius would have to preserve its five-point fixed set, impossible for an action with two ten-point orbits.

Run node replay.js for both path and automorphism counts, the finite determinant/power checks, and the torsion chart computations. The local Tate argument is the arithmetic input to the finite checks.
