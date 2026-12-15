# The Berggren orientation twist and the volume collar are different tests

This combines the [orientation twist classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) with the corrected [literal parent/children Smith calculation](berggren-tetrahedron-smith-finite-projective-three-to-five.md). Put Q=-H, so that the twist d=-D reads Y²=DQ(t), with Q(t)=3t⁴−16t³+30t²−32t+27. In the infinity chart use Q∞(s)=s⁴Q(1/s). Call a primitive parent volume-visible at precision p^k if the determinant of its half-edge matrix is nonzero mod p^k. This is a precision test, not the assertion of rank three over a nonfield.

## Odd primes above 3

At the four flat slopes 0,1,−1,∞, the homogeneous quartic values are 3 times 3², 2², 6², 1² respectively. For p>3 all are units. Thus either all four projective residue balls split the orientation, namely if p∤D and (3D/p)=+1, or none do. If p divides D, the quartic has to vanish mod p for the twist to split, so its splitting charts automatically have full volume mod p. If p∤D, subtract 4/(p+1) from the peer's total split density precisely in the all-four case to get the joint split/full-rank density. This uses the uniform measure on projective cylinders. It is also valid at 5 by the same ball argument, using the separate local census rather than the good-prime elliptic trace formula there. In particular for D=3 the orientation splits everywhere at 5 but exactly 2 of the 6 charts have volume mod 5.

## The ternary split fraction is not volume visibility

Take D=3. Each of the four mod-3 projective balls is a simple-root ball of Q in its own chart. In each, the derivative is a unit: Q' is 1 mod 3 in the finite chart and Q∞'(0) is 2 mod 3. At centers 0 and −1, the quartic center value has valuation 3; at 1 and ∞ it has valuation 1. All four center values divided by 3 are literal squares. On a ball at distance valuation ≥r from a center, Q is a bijective isometry onto its center value plus 3^r Z₃ (by the unit derivative). If r exceeds the center value's valuation the whole ball splits. Otherwise Q is uniform on 3^r Z₃. The fraction with odd valuation and square leading unit, precisely when 3Q is a square, is 3/8 if r is odd and 1/8 if r is even. This gives the following conditional split fractions at a center:

    radius threshold    0 and −1    1 and ∞
    r=1                 3/8         3/8
    r=2                 1/8         1
    r=3                 3/8         1
    r≥4                 1           1

Each ball of threshold r has unconditioned measure 1/(4·3^(r−1)). The volume determinant is a unit times the distance to the center at 0,−1 (one vanishing factor), and a unit times its square at 1,∞ (two vanishing factors). Hence one must exclude at threshold k in the first pair and ceil(k/2) in the second pair. Subtract those four split-ball masses from 3/8 to get the joint density at every precision. At mod 3,9,27,81 the joint densities are respectively 0, 1/6, 3/16, 41/216. For example at mod 9 the rank-one pair contributes zero, and the first pair contributes 2(3/32−1/96)=1/6. At mod 27 the first pair's contribution stays fixed (the valuation-two shell cannot split), while the rank-one pair adds 2(3/32−1/12)=1/48. At mod 81 the excluded mass is 2·(1/108+1/12)=5/27, giving 41/216. 

These are local densities on projective parameters, not a claim about rational points for other twists or about the distinguished Fermat spine.
