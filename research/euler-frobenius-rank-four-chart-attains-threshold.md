# The rank-four ceiling is attained by a different Frobenius chart

[The high-support theorem](https://github.com/eliottcassidy2000/math/blob/811eb47ca53d1beb492b1b788db586023643bee0/research/euler-frobenius-pure-chart-second-optimum.md) says that above (5/8)·2^n every pure-switching support lies in the canonical four-block chart. The threshold is exact: for every n≥5 a rank-four chart has exactly 10·2^(n−4) directions, including directions of valuation two. It is therefore the largest pure support not contained in the canonical four-block support.

Work first modulo t⁴, writing x₀,x₁,x₂,x₃ for the coefficients of x. On this quotient use the bilinear cocycle over F₂
    c(x,y)=x₀(y₀+y₁+y₂+y₃)+x₁(y₁+y₂)+x₂y₂,
and define the central extension on (x,e) by adding e+f+c(x,y) in the sign coordinate of the product. Pull it back along V→V/t⁴. Its square form q(x)=c(x,x) has rank four: the polar matrix has off-diagonal ones at 01,02,03,12 and is nonsingular (row 3 first forces x₀=0, then rows 1,2,0 force the rest). It takes value 1 on the ten masks
    1,2,3,4,5,6,10,12,14,15
when x₀ is the low bit. In particular it takes value 1 on t².

Lift J through the extension by adding g(x)=x₁(x₀+x₂) to the sign when replacing x with Jx. The bilinear difference c(Jx,Jy)+c(x,y) is exactly the polarization of g: this follows by the substitution x'_i=x_i+x_(i−1), and similarly for y. Thus this is an actual extension automorphism and preserves q. Adding g along four consecutive J steps gives exactly x₀. One can check this by the same substitution (J²x=x+t²x, J³x=x+tx+t²x+t³x), so the lift after the fourth step is the character x₀. The eighth step is identity on the sign coordinate.

For n≥5, every direction of valuation zero has J-orbit length a multiple of eight, so its lift closes with no sign. The directions contributing q=1 have valuations zero, one, or two. If the valuation is positive, x₀=0 and full four-step blocks have no sign; if its J-orbit has length two (the only potential short case here would have valuation at least n−2≥3), q is zero. Thus every oriented orbit admits a consistent sign assignment, odd under the central sign. As in the quaternion chart, use any section s(x) and orient by the sign assigned to s(x)^(-1)s(y). Translation by a lift and application of the lifted J change the section only by vertex switching. This gives the claimed pure chart.

The earlier quadratic character-sum bound gives at most (5/8)·2^n whenever the support does not lie in the four-block chart, so this example attains that distinct ceiling. This is a second *form* of chart, not a different support obtained by deleting some arcs from the rank-two optimum.
