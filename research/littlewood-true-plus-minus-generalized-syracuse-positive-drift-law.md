# True ±1 Syracuse at arbitrary odd multiplier: rational spine and positive-drift escape density

Extends the [generalized zero-regiment handoff](https://github.com/eliottcassidy2000/math/commit/9b8ae3c02308cbbb63856099c1d7bcbafb9ff9a9) and our [handoff overshoot law](littlewood-collatz-handoff-fluctuation-law-overshoot-density.md). The former uses ax+(a−2)c so that the fixed affine center stays integer. To retain the literal ax±1 maps at every odd a, the correct spine coordinate is rationally shifted.

Let a≥3 odd, ε=±1, T(x)=oddpart(ax+ε) for positive odd x. Define r=(a−2)x+ε and m=v2(r), q=r/2^m odd. (For a=3, ε=−1, x=1 is the stationary zero-spine exceptional case and is omitted.) Under the one-halving affine map F(x)=(ax+ε)/2,
    (a−2)F(x)+ε = a r/2.
The first m−1 accelerated steps are therefore single halvings, and the mth hands off with w=v2(a^m q−ε). The exact positive odd endpoint is
```
H(x)=(a^m q−ε)/((a−2)2^w)
    =(a^m/2^(m+w)) [x+(ε/(a−2))(1−(2/a)^m)].
```
The denominator a−2 divides the odd numerator because it is the exact affine iterate, independently of its odd dyadic valuation. The true trajectory ascends at every intermediate step (apart from stationary 1 on a=3,ε=−1). This is the literal ±1 generalized Syracuse handoff, not a relabeled modified integer map.

Since a−2 is odd, x↦r is an invertible 2-adic coordinate map preserving the even interval's uniform density. Conditional on m, odd q is Haar; multiplication by a permutes it and w is geometric, independently. Conditional on (m,w), the handoff affine map onto odd 2-adics has odd unit coefficient, so successive registers are i.i.d. geometric. Exactly the same finite cylinder density law holds for every odd multiplier and both signs. The mean log slope is 2 log(a/4), negative at a3 and positive for every odd a≥5. The sign and rational fixed-center shift change the affine offsets but not the slope-symbolic law.

## Positive-drift generalization: exact limiting no-retreat density

Put X=M log(a/2)−W log2 and Y_r=sum X_j. The finite no-retreat natural density is u_r=Prob(Y_j>0 for j≤r), by the same exact rational-cylinder argument (no slope product can equal 1). For a≥5 the mean is positive, and the fluctuation generating identity [Sparre Andersen](https://journals.msp.org/mscand/article/view/2938) now gives

    lim_(r→∞) u_r = exp(−sum_(j≥1) Prob(Y_j<0)/j) > 0.

Indeed the survival generating function is (1−z)^−1 exp(−sum Prob(Y_j<0) z^j/j), and the negative probability sum converges by a negative exponential tilt. Abelian convergence and monotonicity give the stated limit. Each probability can be computed with the same two negative-binomial sums as before, now comparing a^A to 2^(A+B). This is an exact limiting finite-density statement for both ax+1 and ax−1, not a theorem of positive-integer divergence (interchange of infinite trajectory and density is still unjustified).

Numerical finite-prefix estimates with 180 moments, not asserted as high-precision certified values: a=5 limit ≈0.352 (tail of omitted log sum about 0.00012 by the optimal negative tilt); a=7 ≈0.601503; a=9 ≈0.772260; a=11 ≈0.800551. These quantify the drift crossover underlying the abstract 3→5 motif, not a graph-theoretic equivalence.

## Rare downward excursion under positive drift

For θ in (0,1), let
    G_a(s)=((a/2)^s/(2−(a/2)^s)) · (2^(−s)/(2−2^(−s))).
There is a unique θ_a in (0,1) with G_a(−θ_a)=1: log G is strictly convex, derivative at zero is positive, and it diverges as s→−1+. Approximate roots are .349081 (a5), .626499 (a7), .741892 (a9), .804148 (a11).

Change measure by exp(−θ_a Y_r), a true martingale. Under the tilted law the geometric continuation parameters are (a/2)^(-θ_a)/2 and 2^(θ_a)/2; log drift is strictly negative by convexity. For any A≥1 consider the first step falling strictly below −log A (for A=1 this is first strict retreat). Under the new law this occurs almost surely. Conditional on previous height, next multiplicative mark M and crossing, the cooling register W is its minimal required integer plus an independent geometric failure count with continuation β=2^(θ_a)/2. The overshoot O is therefore e+G log2 with 0<e≤log2. Thus conditional E_tilt exp(−θ_a O)=exp(−θ_a e)·(1−β)/(1−β·2^(−θ_a))=exp(−θ_a e)·(2−2^(θ_a)).

Changing measure back at the finite first passage and summing those events gives the exact scale-free inequalities:
```
2^(−θ_a)(2−2^(θ_a)) A^(−θ_a)
    ≤ Prob(inf_(r≥1) product P_j < 1/A)
    ≤ (2−2^(θ_a)) A^(−θ_a).
```
This is the positive-drift counterpart of the a3 ascent exponent one. In particular, at A=1 the limiting no-retreat density is at least 2^(θ_a)−1 and at most 2−2^(1−θ_a). It gives explicit uniform survival bounds for each generalized multiplier, but neither proves divergence of individual integers nor says an actual positive-integer basin shares the limiting density at infinite time.

## Archive roots

[Generalized 3→5 drift threshold](https://github.com/eliottcassidy2000/math/commit/9b8ae3c02308cbbb63856099c1d7bcbafb9ff9a9) retains the integer fixed-center variant; [3–5–15 Moore hinge](https://github.com/eliottcassidy2000/math/commit/c7deb62c1db4b68bd3d16a2d3552d5103dc0429a) suggests comparing slope sign without mistaking an echo for an equivalence; [valuation-word poset / Gauss-sum audit](https://github.com/eliottcassidy2000/math/commit/7d59c60648c541cb4ca2d86635f25a916eb1844c) supplies named path words; [modular handoff resolvent](littlewood-zero-regiment-handoff-modular-harmonic-transport.md) also extends to F=(ax+ε)/2 whenever the odd modulus is coprime to a and the sign is a unit (the affine commutator remains a nonzero unit translation). These exact finite-density and tilted slope laws do not prove standard Collatz, or a prime sign independence result for Gilbreath.
