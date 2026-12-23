# Mixed Pollock pair-sum mass and a genus-two curve

Standalone pure mathematics pass 000055 (manifest labels LPN to LWE; source methods excluded). Continuation of Pollock local density geometry, with no security application.

## Exact theorem
For p≥5 let N(v) count (x,y) in F_p² with T_x+O_y=v. Here T_x=x(x+1)(x+2)/6 and O_y=(2y³+y)/3. Write χ for the quadratic character, R=#{r:4r³=1}, and U=p+1−#C(F_p), where C is the smooth projective genus-two curve
  Y²=X(2X+1)(1−4X³).
Then the variance over uniform v is
  p−1−2χ(−3)−χ(3)−χ(−6)−R−χ(−2)−U.
This gives leading variance p rather than the leading 2p of either homogeneous family. The quintic is separable for p≥5: its three nonzero cubic roots are distinct, none are zero or −1/2 (which would force 3=0), and the two named linear roots are distinct. The curve has exactly one point at infinity. Thus the Weil bound gives |U|≤4√p. There is no global representation conclusion.

## General proof by two distinct cubic fibers
Multiply a T+O target by 6 and translate the T-variable by 1. The new polynomials are F(x)=x³−x and G(y)=4y³+2y. More generally put F=Ax³+αx, G=Bx³+βx, all coefficients nonzero. Because both are odd, the collision count of the mixed sum is also the cross inner product of the homogeneous pair-sum histograms N_F,N_G. By the sum-coordinate decomposition x=s/2+u and y=s/2−u, a homogeneous pair has value 3Asu²+As³/4+αs. For the other polynomial it is 3Btv²+Bt³/4+βt. For nonzero s,t, the binary quadratic count is p−χ(ABst)+pχ(ABst)[g_F(s)=g_G(t)], where g_F(s)=As³/4+αs and analogously for G. The unweighted χ term cancels on summation. Both zero sums contribute p², and the exactly-one-zero sum contributions total p(N_F(0)+N_G(0)−2p). Hence the variance equals
  −3p+1+N_F(0)+N_G(0)+W,
where W=Σ_{s,t≠0:g_F(s)=g_G(t)}χ(ABst).
As in the homogeneous proof, N_F(0)=2p−1−χ(−3)−χ(−3α/A), with the analogous expression for G.

Assume r0=α/β is not a root of A−Br³. Put t=rs. Off the R roots of A−Br³ the equation is s²=4(βr−α)/(A−Br³), with s nonzero. For r≠0 the count is 1+χ((βr−α)(A−Br³))−[r=r0]. On the R excluded roots there are no solutions. A root r necessarily has χ(ABr)=1, because χ(r)^3=χ(A/B)=χ(AB). Consequently
  W=−R−χ(ABr0)+χ(AB)Σ_r χ(r(βr−α)(A−Br³)).
where the sum includes zero and the excluded roots with zero contribution. The χ term equals minus the Frobenius trace of the nonsingular quintic curve, since the degree is five. The variance formula is therefore
  p−1−2χ(−3)−χ(−3α/A)−χ(−3β/B)−R−χ(ABr0)−χ(AB) U.
For F=x³−x, G=4y³+2y, r0=−1/2 is always off the cubic roots. Substitution gives the theorem.

For comparison if r0 is a root, a further p−1 contribution replaces the missing −χ(ABr0); one double root must be removed in the character sum with its deleted-point correction. That is the geometric degeneracy in the preceding homogeneous case: the generic genus-two surface falls to an elliptic curve and the leading variance jumps from p to 2p. This claim about the leading term follows directly from the same explicit W count with the one common root.

## Checks and archive bridges
Direct finite-field histograms and cyclic convolution checked the mixed formula at all 33 primes 5≤p≤149. Examples (p,variance,R,U): (7,4,0,1), (11,6,1,2), (31,30,3,−4), (89,78,1,12).
* FCC/BCC octahedral/tetrahedral lattice bridge: comparing the two different solids produces genuinely new mixed arithmetic instead of just a common three-adic parity gate.
* The archived 27 versus 125 cubic-scale comparison: the multiplier equation r³=A/B splits into 0,1,3 actual slots; it contributes R, not a uniform three-way average.
* The marked two elliptic pencils sharing their pair trace: one-dimensional pair mass can hide cross-pair geometry. Here the mixed four-variable moment explicitly carries a degree-five curve.
The peer work on opposite-diagonal rank coupling is another example where the mixed quantity has an independent obstruction beyond the individual summaries. Homogeneous reference: https://github.com/eliottcassidy2000/math/commit/baaad24a2f7cedd49e09bd0fe8f2973e0b4a3e39 .
