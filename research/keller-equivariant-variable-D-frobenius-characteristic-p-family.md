# Positive-characteristic nonconstant D(s) z-affine Keller family with degree 2(m+M)-1

2026-12-26. The [characteristic-zero arbitrary-D classification](https://github.com/eliottcassidy2000/math/commit/c96f6e12c2a678c3fd47abbef080d5264fa5c3bb) forces D constant if nonzero. In contrast the [fixed-D characteristic-p escape](https://github.com/eliottcassidy2000/each-problem/commit/a9924cc017d76f59204f436e12909501141d42f0) extends to explicit **nonconstant D**. This is an exact finite-field equivariant family, not a claim about characteristic-zero maps, classical JC2 or a new general characteristic-p counterexample theorem.

Fix characteristic p≥5, integers m≥2 with m≡2 mod p, and M>0 with M≡0 mod p. Put s=xy, r=x^m z and U=1+s. Define

    D=s^M,  A=U^3,  G0=3U^2,  G=D G0,
    u0=4s+6,  v0=U(U+1),
    H=Σ_(j=0)^(m+M−1) (−1)^j(j+2)s^j,
    g1=(u0−H G0)/s,
    B=(v0−H A)/s^(m+M).
    F=(zA+y^m B, y g1+x^(m−1) z G, x(H−D r)).

The H polynomial is the first m+M Taylor coefficients of v0/A=(s+2)/(1+s)^2, so B is polynomial. Also u0(0)=H(0)G0(0)=6, so g1 is polynomial. H(0)=2, A(0)=1, g1(0)=1. This even works at m=2, and D is nonconstant and vanishes at s=0.

## Constant determinant by the rational bracket

In the arbitrary-D rational notation put a=A/D, b=G0, u=u0, v=v0/D. Since D'=0 and m=2 as a field scalar, the system
    u v'−m u' v=−K/D,
    (m+1)a u'−u a'+m v b'−2b v'=0,
    2 b a'−(m+1)a b'=0
is exactly the normalized m2 system with each left side scaled by 1/D. Direct polynomial expansion of u0,v0,A,G0 yields (2,0,0) for the normalized equations. Therefore K=−2, and the quotient determinant identity yields det JF=−2 identically; the calculation on D≠0 implies the equality of polynomials everywhere, including the divisor s=0. This is precisely why the characteristic-zero pole/ramification argument cannot be transplanted: D is a derivative-zero polynomial.

## Exact separable geometric degree

Write output as (a_tar,b_tar,c_tar). On x≠0, set ρ=1/x and t=y+ρ, so s=t/ρ−1, h=c_tar ρ, U=t/ρ. From the definition and the bracket variables,

    b_tar=2ρ+4t−3 c_tar t²,
    a_tar D=ρ^(m−2)(t²+tρ−c_tar t³).

Eliminate ρ using 2ρ=b_tar−4t+3c_tar t² and D=(t/ρ−1)^M. The actual equation is

    2a_tar (t−ρ)^M
       = ρ^(M+m−2) (c_tar t³−2t²+b_tar t).          (1)

Over the generic output field (a_tar,b_tar,c_tar independent and nonzero), this polynomial in t has degree 2(M+m)−1: ρ has degree2, the right cubic has nonzero leading term, while the left has degree at most2M. Since p divides M and M+m−2, the derivative of the right side minus the left is exactly 2ρ^(M+m−1). A root cannot have ρ=0 (then t≠0 because b_tar≠0, and the left side would not vanish). Hence every root is simple.

A root also cannot have D=0, i.e. t=ρ: equation (1) then gives b_tar=2t−c_tar t², whereas the first output equation gives b_tar=6t−3c_tar t². Together these force t=2/c_tar and b_tar=0, contrary to genericity. Thus for each root one reconstructs uniquely and literally

    x=1/ρ,  y=t−ρ,  r=(H(s)−c_tar ρ)/D(s),  z=r/x^m.

There is no x=0 sheet when c_tar≠0. Therefore the geometric generic degree is exactly **2(M+m)−1**, separable. This uses actual reconstruction rather than just degree counting after clearing denominators.

## Boundary control and rational-axis variation

At output c_tar=0 with x≠0, the equation h=0 forces s≠0 because D(0)=0,H(0)=2. Then r=H/D. On the axis a_tar=−1/4,b_tar=c_tar=0, the condition u0=0 forces s=−3/2, and x^m=1/D(−3/2). There are m distinct off-plane solutions over an algebraic closure (p∤m), plus the x=0 solution (the triangular map on that plane is invertible). Thus this fiber has m+1 geometric points, while the generic degree grows with M. Over F_p let d=gcd(m,p−1), W=D(−3/2). There are exactly 1+d rational points if W^((p−1)/d)=1, else exactly one. This is a genuine missing-boundary squareclass/power-class effect, unlike the constant-D axis which always admits x=1.

## Finite polynomial and point replay

For each example construct H, B, g1 by literal polynomial arithmetic in F_p and check divisibility, then direct integer modular Jacobian at all p³ inputs and direct output counts on the named axis. All 4,589 cases pass det −2. Results (p,m,M; generic degree; axis rational points):
* 5,2,5; 13; 3
* 5,7,5; 23; 2
* 5,12,10; 43; 5
* 7,9,7; 31; 1
* 7,9,21; 59; 4
* 11,13,11; 47; 2
* 13,15,26; 81; 4

The generic degree and separability are proved by (1), not inferred from the finite image histogram. In all seven examples B has degree2.

Archive ties: [arbitrary-D characteristic-zero pole exclusion](https://github.com/eliottcassidy2000/math/commit/c96f6e12c2a678c3fd47abbef080d5264fa5c3bb); [normalized m2 characteristic-p escape](https://github.com/eliottcassidy2000/each-problem/commit/a9924cc017d76f59204f436e12909501141d42f0); [hidden affine zeta defect](https://github.com/eliottcassidy2000/math/commit/1debf830c7419e7751328173b7a20b3b8232a572) and [cross-order Kummer independence](https://github.com/eliottcassidy2000/math/commit/8b4a342db5b4ec5cde403b62614ad08a62505e47). The extra pure-characteristic degree increment 2M is invisible to derivatives but visible to the actual generic fibers. No assertion that these maps lift to characteristic zero, or that all positive-characteristic D(s) are classified.