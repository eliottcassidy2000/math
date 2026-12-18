# Exact deadline optimization for nonconvex penalties

The [smooth penalty solution](https://github.com/eliottcassidy2000/math/blob/e13d965c49298aff5f4371d81fa48a67b6d4c/research/heraclitus-gilbreath-deadline-sharp-mesh-and-monge-menu.md) applies when the unconstrained reconstructed prior is nonnegative. A convex envelope gives the exact optimizer even when that prior would have negative parts. The linear pieces of the envelope identify which deadlines are pooled away.

Use arithmetic masses a≤u≤b with 0<a<b, and realize the suffix as a uniform point on [0,u]. All u≥a, so the uniform detail on [0,a] is uninformative; this is equivalent to censoring the exponential channel at zero in log coordinates. Let c(u) be a Lipschitz cost charged to input u (in particular a smooth cost in log coordinates fits). On [a,b] set F(u)=u(log u+c(u)), and extend to [0,a] by the line joining 0 to F(a). Let G be the greatest convex minorant of F on [0,b]. Then

    Z = ∫_0^b exp(−G'(y)) dy,
    sup_pi [I(U;Y)−E c(U)] = log Z,
    optimal output density R(y)=exp(−G'(y))/Z.

The unique optimal prior is recovered by the Stieltjes measure −u dR(u) on (0,b], extending R by zero at b (so the downward endpoint jump is included). Any interval on which G is affine contributes no interior input mass. On a finite bank the identical recipe uses the piecewise linear interpolation of F at 0 and the named masses; the lower convex hull pools adjacent incompatible secants.

## Proof

The convex envelope joins the two endpoints and is Lipschitz. For example the endpoint cones with slopes equal to plus and minus the Lipschitz constant are affine minorants; the envelope lies above them, which bounds its convex slopes from both sides. G is affine on each open component of {G<F}: locally, a short chord of G stays below F by the positive slack, so maximality forces equality with its chord. G is linear on [0,a], because replacing that part by the chord from 0 to G(a) is convex and lies below the linear F there.

Thus R is bounded, nonincreasing, and constant on [0,a). Extend it by zero at b. Integration by parts gives ∫_(0,b] −u dR(u)=∫_0^b R(y)dy=1. Its reconstructed output equals R almost everywhere because the conditional density is u⁻¹ on [0,u], and the integral of u⁻¹ against the Stieltjes prior over u≥y is R(y) almost everywhere. The prior is supported on contact points G=F and allowed inputs: on any noncontact interval G' is constant, and no mass lies below a. In a finite bank, the interpolation is linear between vertices, and so is its lower hull, giving the same support claim.

For a conditional uniform output at u, its relative entropy from R is log Z+G(u)/u−log u, by integration of G'(y). Averaging yields the exact identity for every input prior pi:

    log Z − (I(U;Y)−E c(U))
      = KL(P_Y || R) + E[(F(U)−G(U))/U].

Both terms are nonnegative and both vanish for the reconstructed prior. Equality forces the output density R, and the Stieltjes inversion is unique. The second term is a separately measurable cost of placing input on a pooled-out deadline. When F is already convex, it disappears identically and the formula reduces to the smooth penalty solution.

## An explicit support collapse

Take a=1, b=e^L and reward large squared log-deadlines, c(u)=−(log u)². Then F''(u)=(−1−2 log u)/u<0 in (1,b). Hence no interior log deadline is ever used. For 0<L<1 the hull uses 0,1,b since F(1)=0 and F(b)>0, and the two allowed endpoint deadlines both receive positive mass. At L=1 the slopes tie; at L>1 the hull is a single line from 0 to b. In both latter regimes the unique optimum puts all input at the largest deadline. This is a sharp collapse at L=1 even though the original feasible deadline set is a continuum.

This result is for the nested suffix channel and its penalized information, not for a prime-gap distribution or a proof of Gilbreath.
