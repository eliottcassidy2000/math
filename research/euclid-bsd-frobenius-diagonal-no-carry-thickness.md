# A no-carry test for the Chapter 15 diagonal implication

**Scope:** ordinary local ideal, sharp on the special fiber, with a sufficient bound on its thickening. This neither compares mixed-family kernels nor verifies a saturated endpoint or a global rank claim.

[Chapter 15.5, ordinary calculation](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61321-L61355) uses total degree to get an inclusion. Following [Hardy's joint-kernel audit](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), keep all three divisor equations on one ordinary source. The arithmetic that governs cancellation on its special fiber is the same digitwise expansion that gives the Sierpiński stencil for Rule 90 at two. The [gluing atlas, cards A01 and A03](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explains why to keep the three separate thickness marks rather than their sum.

## Exact threshold in characteristic q

Let A,B,C be the orders of the xz diagonal, the yz diagonal, and the Frobenius bracket respectively. Here q is prime. At a common geometric point, choose the affine chart for the pencil u and write U=u(x)-u(z), V=u(y)-u(z), F=u(x)-u(y)^q. Put g=u(z)^q-u(z). The identity in this chart on the special fiber is g=U-F-V^q. The other projective chart works by interchanging coordinates. First suppose the pencil is unramified. Then U,V are diagonal parameters and (U,V,F) are formal coordinates: in the diagonal direction the bracket is u(z)-u(z)^q, transverse with unit derivative. Our quotient is the three-variable box U^A=V^B=F^C=0. Set J=ceil(B/q). Its exact threshold h (least positive exponent with g^h=0) is

    h = 1 + max(a+c+j : 0<=a<A, 0<=c<C, 0<=j<J,
                         the base-q sum a+c+j has no carry).

A term in the expansion of g^d is indexed uniquely by (a,c,j), with V exponent qj. Write d in base q and expand each digit factor using Frobenius. Its coefficient is nonzero precisely when the three digits at every place sum to the digit of d without carry; the individual digit multinomials are units. This proves the formula and gives an eight-state digit calculation: scan from the most significant digit down, recording for each summand whether its upper bound is still tight.

For a ramified pencil choose honest diagonal parameters s,t from a parameter on E instead. On the special fiber U=s times a power-series factor and V=t times another; those factors need not be units, so the numerical formula above is *not* asserted there. It still gives a sufficient threshold there, since U^A and V^B vanish and F^C=0 in the quotient. In particular the maximum over the geometric support equals the displayed formula whenever there is any unramified sector. Units used in writing the bracket or marker in local pencil charts do not affect vanishing.

At q=5 and A=C=4, B=20, the three caps are 3,3,3. The first zero power is 5, not the degree-only ceiling 10. For A=C=4·5^r and B=20·5^r the exact threshold is 5^(r+1), versus 12·5^r−2 from total degree. The top digit can reach 4 without carry, and one lower tail can fill every lower digit. A sparse multinomial replay at q=2,3,5,7 and all A,C,J from 1 to 8 agreed in 2,048 boxes.

## Thickened ordinary box

Over the ordinary ring modulo q^D, take the quotient by the three divisor powers first. If the special-fiber formula gives h then g^h belongs to q times that quotient, so g^(hD)=0. One can take the smaller of hD and the manuscript's total-degree bound; hD need not be sharp. The explicit saving in the example is a special-fiber result, not an asymptotic improvement at the manuscript's linked values of K and D. In the actual argument the comparison with mixed-family maps on a shared source and the intrinsic endpoint embedding still have to be checked separately.

## Balanced boxes: the full rank profile, not only the cutoff

Work on the unramified special fiber with A=C=(q−1)q^r and B=(q−1)q^(r+1). For the operator given by g^(q^r), Frobenius makes the three steps in U,F,V respectively q^r,q^r,q^(r+1). Splitting by the exponent residues therefore gives exactly q^(3r+1) identical cubes of side q−1. Signs may be absorbed by units. Each cube has a single Jordan block of size q−1 and q²−3q+2 blocks of size q for multiplication by the sum of its three coordinates.

Here is an elementary calculation. Write V_m=k[x]/x^m with the operator multiplication by x and let operators add on tensor products. For 1≤m≤q, V_q⊗V_m is free of rank m over k[T]/T^q: substitute T=x+y and use x^q=T^q−y^q, with y^q=0. Tensor the exact sequence V_(q−1)→V_q→V_1 with V_m. The resulting quotient of the free module is V_m. Choose a generator mapping to a unit modulo T^m and subtract multiples of it from the other generators. The kernel is then V_(q−m) plus m−1 free copies of V_q. Applying this twice gives the stated cube decomposition; V_0 means zero. Thus for every k the exact image length of g^(k q^r) on the balanced box is
     
    q^(3r+1) * ((q²−3q+2) max(q−k,0) + max(q−1−k,0)).

At q=5 and r=0 the ranks on the 320-dimensional box at powers 0 through 5 are 320,255,190,125,60,0. Direct elimination on a single 64-dimensional cube gave 64,51,38,25,12,0. This is a special-fiber rank profile for the three-divisor quotient, not the DVR Smith profile for the later auxiliary power.
