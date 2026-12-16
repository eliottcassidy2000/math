# Three square joins specify one Kummer class, not the whole elliptic curve

Keep the fixed sharp (32,32) tapes, and a third inverse tape of length l, odd count h, at the rising landing j=3q+r, r∈{1,2}. The original seeds and both joins are unchanged. This refines [Ramanujan's finite elliptic bank](https://github.com/eliottcassidy2000/math/blob/978ff07508b586835bf558f5578c78a2b7df3f1b/research/ramanujan-collatz-third-square-join-bounded-length-elliptic-cut.md) into an exact square-class test for the three sums, prior to integrality, positivity and trajectory checks. No seam is required. It applies to both open landings 4 and 5 and does not claim a longer exclusion.

Write the three affine forms as L_i(B)=a_i(B−ρ_i) with B=n+5 and a_i>0. The slopes are

    a1=P/(2J), a2=3P/(4J), a3=3^(2q+r−h)(2^l+3^h)/2^j,
    P=14755320499, J=3^20.

Put A=a1a2a3, e_i=Aρ_i, X=AB and Y=A√(L1 L2 L3). Then

    E: Y²=(X−e1)(X−e2)(X−e3).

The roots e_i are distinct by Ramanujan's dyadic argument. If we only require Y to be rational, we have lost the two independent square-class coordinates, not merely whether the product is positive. Away from the roots, three separate rational squares are equivalent to imposing the one full-two-descent label

    ([X−e1],[X−e2],[X−e3]) = ([3P C],[2P C],[6]),
    C=2^j·3^(2q+r−h)·(2^l+3^h) in Q*/Q*².

Indeed X−e_i=(A/a_i)L_i, J is a square, and (a1a2) has square class 6. Only two coordinates are independent since the product class is 1. In particular the **third coordinate always has class 6, for every retained tape and either landing**. The label depends on (j,l,h) but not the additive tape offset. The e_i still vary with that offset, so same label does not mean same elliptic curve.

The usual [split full 2-descent map](https://math.bu.edu/people/drhast/Notes/Math844-elliptic-curves-notes.pdf#page=118) has kernel 2E(Q). Hence the acceptable E(Q) points are empty or exactly the part of one coset of 2E(Q) outside the branch points and infinity (retain positivity and integrality afterward). Equivalently evaluate local solubility of the marked cover

    (A/a1) u1² − (A/a2) u2² = e2−e1,
    (A/a1) u1² − (A/a3) u3² = e3−e1.

This equality of marks does not require >0 heights, and it gives a necessary squareclass restriction independent of any finite prime bank. For any rational point with these equations the common X=e_i+(A/a_i)u_i² gives the three squares simultaneously. Homogenization gives a smooth genus-one cover with map to E of degree four: at a generic X there are eight independent sign choices, while the sign of Y=A u1u2u3 selects four. The cover is geometrically unramified because X−e_i has divisor 2(e_i,0)−2∞, so adjoining its square root introduces no branch over E. If no local point exists in the prescribed cover, there is no legal third square join even on the no-seam part of the Pell ray.

## One uniform dyadic profile for the entire curve bank

Let λ=(ρ3−ρ2)/(ρ1−ρ2). Here ρ1 and ρ2 have two-adic valuations 3 and 2, while v₂(ρ3)≥4. Thus v₂(λ)=0 and v₂(1−λ)=1. The Legendre-invariant expression

    j(E)=2^8 (1−λ+λ²)^3 / (λ²(1−λ)^2)

therefore has v₂(j(E))=6 exactly, independently of all tape data and the quadratic twist. This makes v₂(j) a uniform structural constraint but not a discriminator between tapes. In contrast the marked Kummer label tests the separate square information. The real/positive Collatz condition enforces X beyond every marked root, so none of the branch-point exceptions enters the application.

## Transfer

In Gilbreath, the [shared-phase cone check](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) only accepts inputs with one common phase. In the local shtuka [three-fiber conductor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e9eeb83236bd45e25565a1898c4d56c3185b17be/sources/project04-full-split-conductor-three-fiber-address-budget.md), three causes have to be separately marked even when an aggregate vanishes. Here passing the product curve is similarly weaker than passing the prescribed individual classes on one X. The concrete next step is to evaluate the two-cover locally for the terminal tapes, not to estimate distribution of the unmarked product elliptic points.
