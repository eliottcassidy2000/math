# Three actual Witt vanishing sectors: an all-weight count in the thickened-diagonal regime

This extends the [first-tail three-sector slice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee8024b46efd4ea8bc2de6cfc03d20d8ef27661f/sources/riemann-original-witt-simultaneous-first-tail-three-sector.md) beyond degree 2p and beyond the first head power, using the [depth-three one-sector normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md). This is a total-weight count, not a separate-slot count or a proof of the whole certificate.

Let p be odd, Witt depth three, e=2. Work over K of characteristic p, with raw t-order cutoffs G_x,G_y,G_d in (0,p]. Write a=ceil(G_x/2), b=ceil(G_y/2), c=ceil(G_d/2). These are at most (p+1)/2. Distinct cutoffs give a slightly stronger statement than the source's equal cutoffs. In the original notation G=p^2 g for w530030. The e=1 condition and the two separate-slot cutoffs of w516496 are not imposed here (so the count applies to an individual total degree of that certificate when those restrictions are vacuous and r=2). Primary source: [sector matrices](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37) and [vanishing/certificate tests](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L37).

Write x,y for heads and X,Y for first tails, of degrees 1,1,p,p. Negating the full second Witt slot, which in odd characteristic negates every coordinate, lets us use the difference d=x−y instead of the original sum. The simultaneous local space is the ideal intersection

    I=(x^a,X),  J=(y^b,Y),  L=(d^c, X−Y+C(x,y)),

extended by two independent free coordinate variables of degree p². Here C=(x^p−y^p−(x−y)^p)/p reduced from the integer polynomial. Indeed the raw orders in an adapted sector are 2,p,0 for its first, second and third Witt coordinates, and 0 on the spectator slot. The first cancellation has corrected order 3p², so it does not remove or add any elements below the threshold under consideration: in the one-sector normal form, the monomials of order <G have first-tail exponent and correction exponent both zero, and precisely the head exponents <ceil(G/2). The ideal description follows, including at G=p.

## Why the carry changes no dimensions here

Since I,J concern disjoint variables, their intersection is IJ. Modulo L write x=y+d, X=Y−C. In S=K[y,d,Y]/(d^c) the image of IJ has generators

    x^a y^b,   x^a Y,   y^b(Y−C),   Y(Y−C).

In K[y,d]/(d^c,x^a) the two powers form a regular sequence; the last possible nonzero degree is a+c−2. Hence C is in (x^a,d^c) because p≥a+c−1. In K[y,d]/(d^c,x^a y^b) the last possible degree is a+b+c−2 by the same argument, so y^b C is in (x^a y^b,d^c). The regularity in both cases follows because modulo d the second polynomial is a nonzero power of y. Thus the image ideal is exactly

    (x^a y^b, x^a Y, y^b Y, Y²),

in the same quotient coordinates. The carry can change the actual polynomial lifts. It does not change the graded dimensions. This is an absorption in a joint quotient, not a termwise assertion that the carry vanishes on the thicker third sector.

## Formula

Set h_j(z)=1+z+...+z^(j−1) and E(z)=Hilb K[x,y]/(x^a,y^b,(x−y)^c). In the four-variable ring let H=1/[(1−z)²(1−z^p)²]. The all-weight series of the local space is

    [ H − (h_a+h_b+h_c)/((1−z)(1−z^p))
        + h_a h_b + h_c h_(a+b) + z^p E(z) ] / (1−z^(p²))².

Use the two-ideal exact sequences for I,J and IJ,L. For the quotient by IJ+L, the Y^0 piece is the two-power complete intersection of degrees c and a+b, the Y^1 piece is the shifted three-power quotient E, and no higher Y powers survive. This also provides a tiny exact binomial-matrix algorithm for E: in K[x,y]/(x^a,y^b), subtract in each degree n the rank of multiplication by (x−y)^c from degree n−c. This requires only binomial coefficients modulo p and no Witt polynomial expansion.

At p=5 and equal raw cutoff G=3 or 4, the three head thicknesses are two and E=1+2z. The dimensions in total degrees 5 through 15 are 0,1,3,5,8,12,16,21,26,32,40. The first element, in degree 6, is x² y² (x−y)². For a=b=c=1 and n<2p, expansion recovers the earlier first-tail formula. Direct rank replay of the three quotient maps with the actual carry versus the discarded carry agreed on 7,856 homogeneous slices: p=3,5,7,11; all thickness triples in [1,(p+1)/2]; and 0≤n≤2p+5.

What remains is the true separate-slot grading and the range in which the first tail stops being accepted or further exponents impose stronger ideals. The proof uses the carry degree compared with the joint Artinian cutoff. It does not claim a joint diagonal normal form, nor does it transfer to deeper thresholds merely by retaining their three marginal counts.
