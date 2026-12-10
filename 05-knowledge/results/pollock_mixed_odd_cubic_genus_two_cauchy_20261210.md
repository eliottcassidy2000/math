# Two-plus-two cubic mixtures: a general genus-two central factor

December 10, 2026. Generalizes [Shannon’s tetrahedral–octahedral genus-two calculation](https://github.com/eliottcassidy2000/math/commit/d17c9e4284d35b7e9bdb6b42cc43ade2982827e0) to arbitrary pairs of centered cubics, including shifted solid-number families after subtracting their constants. This is a local calculation, not a new analytic estimate.

Let p≥5, with A,B,C,D units in Z_p. Put F(x)=Ax³+Bx, G(y)=Cy³+Dy, and assume AD³−CB³ is a unit. Let χ be the quadratic character extended by zero, ψ=χ(AC), and j_p=# {r∈F_p: Cr³=A}. Form the smooth genus-two curve

    E_mix: y² = r(Dr−B)(A−Cr³),

using coefficients mod p, and write a_p=p+1−#E_mix(F_p). The exact maximum of the local density for F(x₁)+F(x₂)+G(y₁)+G(y₂)=T is at T=0 and equals

    1+1/p − [2χ(−3)+j_p+ψ a_p]/p².

If the original cubics have constants c_F,c_G, the maximum is at T=2c_F+2c_G. This includes the noncommon rail of a tetrahedral–icosahedral balanced mix, at 8/27 for the centered forms in the repo. If AD³=CB³ exactly in Z_p, G((B/D)x)=F(x), so instead the homogeneous elliptic formula applies. The intervening primes instead have the exact collision-depth correction below.

## The trace and the lift correction

Reverse the two G variables by oddness and use pair sums s,t and differences d,e. At the central target the equation is

    As³+4Bs−Ct³−4Dt+3As d²−3Ct e²=0.

At s,t nonzero, count d,e by the split/nonsplit binary form formula: p−ψχ(st) plus pψχ(st) when As³+4Bs=Ct³+4Dt. The first twist sums to zero. On the equality curve use r=t/s, so s²=4(Dr−B)/(A−Cr³). The excluded r are 0, B/D, and the roots Cr³=A, with no overlap by hypothesis. The weighted count is

    Σ_(s,t≠0, equality) χ(st) = −χ(B/D)−j_p ψ−a_p.

In fact st=r s². The untwisted half of the square-root count gives the first two terms after removing the excluded r from Σχ(r)=0 (at cube roots χ(r)=ψ). The other half is the character sum of r(Dr−B)(A−Cr³); the excluded arguments are roots and contribute zero. The separate zero-axis counts are p[(p−1)−χ(−3)(1+χ(B/A))] and its analogue with D/C, by the quadratic character sum. The origin contributes p². The result for the total central mod-p count is

    C₀=p³+p²−p[2χ(−3)+j_p+ψ a_p+b],
    b=(1+χ(−3B/A))(1+χ(−3D/C)).

The b critical vectors are exactly the balanced ± pairs in both families, when both derivatives split. No other cancellation of critical values is possible: the squared values of F and G at a critical point are −4B³/(27A) and −4D³/(27C), distinct modulo p by the hypothesis. Each critical box lifts to a split rank-four quadratic, since its coefficient determinant is a square (within each family the two roots have opposite signs). The regular C₀−b vectors each lift uniformly. At zero the quadratic density is 1+1/p as in the [zero-rail recursion](pollock_four_zero_rail_elliptic_cauchy_20261210.md), and its box comes with p^−2 from the two forced digits. The resulting correction to C₀/p³ is exactly b/p², canceling the displayed b term.

Finally at every finite modulus the two pair histograms convolve; in Fourier space the four-slot weights are S_F²S_G²≥0 because both polynomials are odd. Hence the value at zero is maximal at all depths. The finite formula for C₀ was checked by cyclic convolution for every nonzero A,B, C,D∈{1,2}, and all nondegenerate tested choices at p=5,7,11,13,17,19; more precisely C,D were restricted to {1,2} and A,B ranged over every nonzero residue. The original tetrahedral/octhedral special case uses (A,B,C,D)=(4,−1,2,1), then r=−2z turns the curve into Shannon's model up to a quadratic twist canceled by ψ.

## Collision primes: exact depth penalty

Allow p|AD³−CB³ with all four coefficients still units. Put δ=v_p(AD³−CB³)≥1, with δ=∞ for equality, and write M_hom for the four-slot maximum using F alone. Then exactly

    M_mix = M_hom − 2·1{χ(−3B/A)=1}·(1+1/p)·p^(−δ−1),

with zero subtracted at δ=∞. The Fourier maximum-at-zero proof is unchanged.

Indeed r₀=B/D makes G(r₀x)=F(x) mod p. Thus the central finite-field count and derivative splitting test are the homogeneous ones. With no critical roots every box is regular and the maxima coincide. Otherwise take critical values s_F,s_G that agree mod p. Their squares are −4B³/(27A) and −4D³/(27C), so v_p(s_F−s_G)=δ because their sum is a unit. There are six fully critical residue boxes: four with balanced signs in each family (exact center zero), and two with exact centers ±2(s_F−s_G). All have square determinant, since the total product of the four signs is positive in both cases.

For each of the latter two boxes use the split quaternary density at the negative center divided by p², times p^−2, provided the center is 0 mod p². For valuation v≥0 that density is (1+1/p)(1−p^(−v−1)), by the unit seed and the two-depth recurrence; at zero it is 1+1/p. Hence each loses (1+1/p)p^(−δ−1) relative to a zero-centered box, also valid at δ=1 when it contributes nothing. The other boxes are unchanged. This supplies the exact maximum at every p≥5 where the four coefficients are units.
