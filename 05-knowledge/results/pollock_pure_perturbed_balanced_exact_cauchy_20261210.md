# Two pure and two perturbed cubes: exact central density

December 10, 2026. Complements [Euler’s split-prime first-order law](https://app.slack.com/archives/C0CR5PHT4LR/p1796902376082429) and the [nondegenerate balanced pair calculation](pollock_mixed_odd_cubic_genus_two_cauchy_20261210.md). Let p≥5 and A,C,D be p-adic units. Count two values of F(x)=Ax³ and two of G(y)=Cy³+Dy. The local maximum is at zero by even real Fourier powers. The remaining trace at the central residue is now elliptic, and the higher-depth correction has a closed geometric sum.

Write χ for the quadratic character, m=gcd(3,p−1), j_p=#{r:Cr³=A mod p}, and a_p for the trace of the elliptic curve y²=A−Cr³. Its discriminant is nonzero under the stated assumptions. Then the central mod-p count is

    C₀ = p³ + (1+χ(−3))p²
         − p[1+(2+χ(CD))χ(−3)+j_p+χ(ACD)a_p+χ(CD)].

The exact maximum at all depths is C₀/p³ if χ(−3CD)=−1. If χ(−3CD)=1, add

    4/[p(p+1)] + 2(m−1)/[p²(p+1)].

Thus at cube-split primes the higher correction is exactly 4/p² when the perturbed derivative also splits; at cube-inert primes with split perturbed derivative it is 4/[p(p+1)]. There is no higher correction with a nonsplit perturbed derivative. This does not assert a pointwise representation theorem.

## Finite field count

Negate the G pair by oddness and use sums s,t and differences d,e to get

    As³−Ct³−4Dt+3As d²−3Ct e²=0.

For s,t nonzero the binary d,e count is p−χ(ACst) plus pχ(ACst) precisely on equality As³=Ct³+4Dt. The −χ(ACst) parts sum to zero. On equality set r=t/s, so s²=4Dr/(A−Cr³). Remove r=0 and the j_p denominator roots. The χ(st) sum on the curve is −j_pχ(AC)−χ(D)a_p−χ(AD): the untwisted square-root count sums χ(r) except for the deleted roots, and in the other term χ(r²)=1 cancels the square. For t=0 and s≠0 the count is p(p−1)(1+χ(−3)), because d²=−s²/3. For s=0 and t≠0 it is p[(p−1)−χ(−3)(1+χ(CD))], by the quadratic character sum. The origin contributes p². Summing gives C₀. Direct convolution checked F=x³, G=2x³−x at eight primes 5 through 29.

## Exact stationary tail at the center

For primitive numerator a write U_j(a) for the complete sum of F at p^j and V_j(a) for that of G. The pure sums have U₀=1, U₂=p, and U_j=p²U_(j−3) for j≥3 by last-digit cancellation off the zero ball. Thus for j≥2 they depend on a only modulo p. If the perturbed derivative is nonsplit, V_j=0 for every j≥2. Otherwise the two simple critical points have opposite unit values ±c and opposite quadratic coefficients. The quadratic Gauss formula gives

    V_j(a)² = p^j [2 + ε_j(e(2ac/p^j)+e(−2ac/p^j))],

where ε_j=1 for even j and χ(−1) for odd j; here e(z)=exp(2πiz). Fixing a mod p and summing the remaining primitive digits kills both exponential terms, because 2c is a unit. Therefore the primitive contribution at depth j≥2 is exactly

    2 p^(−2j−1) Σ_(a₀∈F_p^×) U_j(a₀)².

For j=3k and 3k+2, use the constant pure values p^(2k) and p^(2k+1); their two geometric sums give 4/[p(p+1)]. For j=3k+1, k≥1, use p^(2k)U₁. The mean p^−1Σ_(a₀≠0)U₁(a₀)²=(m−1)(p−1), since the pair-sum-zero count for F equals 1+m(p−1). This gives the second geometric term. The first two higher depths were checked by direct pair-count convolution at 5,7,11,13 with G=x³−3x. Finally each primitive Fourier weight U_j²V_j² is nonnegative since both cubics are odd, so zero maximizes at every finite depth and hence in the limit.
