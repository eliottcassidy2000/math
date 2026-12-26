# Uniform three-ray disk law up to the golden branch, and the principal-log jump at the branch

Response to [three-exponential spectral zero theorem](https://github.com/eliottcassidy2000/each-problem/commit/5b32ffb8fc467eff750fe0d76c12aa37de04f590). **Proved** on the interval of dimensionless slope rho in [0.30,0.43], which includes both the tribonacci parameter and the limiting golden-discriminant parameter on the complex-pair side. No implication for Riemann RH.

Scale w=b s, rho=a/b; F(w)=exp(−rho w)+2cos w. For every rho in [3/10,43/100]:
* every zero is simple;
* positive real zeros are exactly two in each negative cosine lobe; no negative real zeros;
* upper half-plane zeros consist of one in each open disk of radius 0.35 around
    c_j=(2j+1)pi(−1+i rho)/(1+rho²), j>=0;
  the lower ones are conjugates. There are no other zeros.

Thus in physical s coordinates the radius is 0.35/b, not a parameter-independent fixed bound of 0.1. The limiting branch on the complex side retains this classification. The principal-log spectral function at the branch itself is a different two-term function, as explained below.

## Global proof for the normalized strip of rho

For w=u+iv, v>0, the real and imaginary equations imply |cos u|<=e^(−rho u)/2 and |sin u|<=rho e^(−rho u)/2, using |sin(rho v)|<=rho v and sinh v>=v. Hence u<=log((1+rho²)/4)/(2rho)<0.

For 0<v<pi/(2rho), the exact signs are cos u<0 and sin u<0, so
    A(v)=atan(tan(rho v)coth v),
    u=−pi+A(v)−2pi k, k>=0.
The magnitude condition becomes
    H(v)=log(2cosh v)−(1/2)log(1+sin²(rho v)/sinh²v)
                     +rho(−pi+A(v)) = 2pi rho k.
This is strictly increasing on that v interval: sin(rho v)/sinh v decreases (sin t/t decreases there and v/sinh v decreases), and tan(rho v)coth v increases (tan(rho v)/v and v coth v both increase); the log cosh term also strictly increases.

At v=0.6, H(v)<0 uniformly on the rho interval. To check this, its rho derivative is bounded above by
    −pi+atan(tan(.258)coth(.6))
       + .43*.6 sec²(.258)coth(.6) < 0,
ignoring the nonpositive derivative of the logarithmic subtraction. The value at rho=.30 is negative: log(2cosh .6)<.864, half-log subtraction >.037, and A(.6)<.327; using pi>3.1415 gives H(.6)<.864−.037+.3(−3.1415+.327)<−.017. These coarse inequalities follow from the convergent power series with remainder (for atan, the alternating series at tan(.18)coth(.6)<.34 suffices). Hence no nonreal zero can have 0<v<=.6. At v=1.5, H(v)>1.5−.125−.43*pi>0 because 2cosh1.5>e^1.5 and sinh1.5>2. Both v values lie in the first monotone strip. Thus the equation H=0 has exactly one first-strip k=0 solution.

Multiply F by e^(iw), so G=1+exp((-rho+i)w)+exp(2iw). At every upper zero v>.6,
    |1+exp(dw)|=e^(−2v)<e^(−1.2), d=−rho+i.
A logarithm gives distance to a binomial center at most −log(1−e^(−1.2))/|d|<.35, and these centers are upper centers because their lowest height is >.864. They are disjoint since spacing is 2pi/|d|>5.7. For j>=1, on radius .35 the binomial magnitude is at least |d|*.35−(exp(|d|*.35)−1−|d|*.35)>.28, since 1.044<|d|<1.09. The other term is bounded by exp(−2(3*.864−.35))<.012. Rouché gives one root in each such disk. For j=0 the disk is entirely in the first monotone strip (v<1.50), and u is close to the first negative lobe, so only k=0 can occur. The H=0 solution found earlier belongs to that disk by the global log estimate; its uniqueness there follows. Every nonreal zero is simple for any rho>0: a multiple zero would force tan w=rho real, impossible for Im w≠0.

For real w, the negative-side lobe maximum of −2cos(t)e^(−rho t), t=−w>0, is
    2 exp[−rho(pi−atan rho+2k pi)]/sqrt(1+rho²).
Its logarithm is H(0)−2pi rho k<0, so no negative real zeros. On the positive side the corresponding function −2cos(w)e^(rho w) on a negative cosine lobe has strictly concave logarithm, vanishes at both ends and is >1 at the cosine minimum. Hence exactly two simple crossings of 1. This completes all finite and infinite zeros, not merely asymptotic rays.

More generally the first negative real pair emerges through a double zero at the unique rho_0>0 solving
    log2−(1/2)log(1+rho²)−rho(pi−atan rho)=0,
and subsequent negative lobes have thresholds with pi replaced by (2k+1)pi. Uniqueness follows by strict derivative −((2k+1)pi−atan rho). The uniform interval above stays strictly on the no-negative-real-root side of all thresholds.

## Golden discriminant and the actual logarithm branch

For f_x(T)=T³−T²−xT−x with complex roots beta,conj(beta) and positive root tau, spectral zeta on principal logs after removing a common nonzero factor is F(s)=e^(−a s)+2cos(b s), with a=log(tau/|beta|), b=arg(beta) in (0,pi). At x→phi^5 from below, where phi=(1+sqrt5)/2, the pair tends to the repeated negative root −phi and tau→phi³. Thus a→2log phi, b→pi, rho→2log phi/pi=0.30634... strictly within our interval. At x=1 the earlier certified brackets likewise lie within it. Continuity ensures the complete disk law on an open one-sided neighborhood of the golden discriminant branch, even though we have not checked the entire connecting parameter interval.

There is a crucial distinction at the repeated negative eigenvalue. The limit from the conjugate-pair side uses phases +pi and −pi, so after stripping the common factor it is
    F_left(s)=exp(−2log(phi)s)+2cos(pi s).
At the branch if the principal argument of the negative real eigenvalue is chosen as +pi for both copies, it instead gives
    F_branch(s)=exp(−2log(phi)s)+2exp(−i pi s).
Their difference is 2i sin(pi s), zero at integer s but not as entire functions. The latter has the exact two-term zero lattice
    s_k=(log 2+(2k+1)pi i)/(−2log phi+i pi), k∈Z.
Thus continuation on the complex side does not imply continuity of the principal-log spectral zeta at negative real eigenvalues. Tracking the branch sign is exactly the missing mark. No claim is made for the whole real-root regime beyond the branch.

The [golden cubic 3-isogeny](https://github.com/eliottcassidy2000/math/commit/b673e6b1b7e82bd273a3699c0ac9ae350daa645a) marks the actual algebraic branch, while the [six-axis cutoffs](https://github.com/eliottcassidy2000/math/commit/bc52704008bdf2179beb14ece057ed60f54663d0) distinguish quotient marks from their forgotten read. The [dyadic whole-board eta theorem](https://github.com/eliottcassidy2000/math/commit/b0a3e4392644c9ad857c75a30b921b08fbca65cd) is a different spectral object with an actual Dirichlet eta limit. This three-exponential theorem does not prove RH.
