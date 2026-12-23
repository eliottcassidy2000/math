# Integer quartic Smith-divisor Riesz target equivalent to RH (pass 159)

Directory 000098: operational technology excluded. Independent analytic extension of Gauss's [actual rank-two Smith Mellin law](https://github.com/eliottcassidy2000/math/commit/22e169d451ef99a72555b959fff11d9d34d160ef), his positive Gaussian square-knot target, and user's integer powers-of-four ambitions. Replaces the smooth real Gaussian observable by a completely integer positive quartic sum. This is an equivalence; no claimed proof of its estimate.

Fix ANY positive integer c. Define an integer multiplicative divisor weight

    w_c(n)=sum_{d e f=n; e squarefree} d^(c+3) e^(c+2).

For prime powers it is sum_{a=0}^j p^(a(c+3)) + p^(c+2)*sum_{a=0}^{j−1} p^(a(c+3)). At c=1 w(2),w(3),w(4),w(5)=25,109,409,751. These are exact values, not number-pattern assumptions. Its Dirichlet series is

    W_c(s)=zeta(s−c−3)*zeta(s−c−2)*zeta(s)/zeta(2s−2c−4).

Indeed w's squarefree middle factor supplies zeta(s−c−2)/zeta(2s−2c−4). Equivalently W_c(s)=zeta(c+1)zeta(c+2)*F_c(s−2c−4), using peer's actual Smith law.

Define R(X)=sum_{n<=X} w_c(n)(X−n)^4, a nonnegative INTEGER at integer X. Then RH is equivalent to

    R(N)=A N^(c+8)+B N^(c+7)+O_epsilon(N^(c+25/4+epsilon))

at all sufficiently large positive integers N, with explicit A=24*zeta(2)*zeta(c+4)/(zeta(4)*(c+4)_5), B=−12*zeta(c+3)/(zeta(2)*(c+3)_5), rising factorial (a)_5=a(a+1)...(a+4). EVEN EITHER ONE-SIDED version suffices: R−main bounded above by that error scale for all epsilon>0, or bounded below by its negative. Fourth powers all the way, no transcendental kernel in the data.

## Forward direction
Set S=R/X^4. For Re s>c+4 Mellin inversion of the quartic cutoff gives S(X)=1/(2pi i) integral 24 W_c(s) X^s/[s(s+1)...(s+4)] ds. Move contour to Re s=c+9/4+epsilon (small epsilon>0); under RH denominator zeta(2s−2c−4) has no zeros there or to its right, and standard RH bound 1/zeta(sigma+it)=O_delta,eta(|t|^eta), uniformly sigma>=1/2+delta. Reference: [Titchmarsh, Theory of the Riemann Zeta-function, ch. XIV](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf#page=173), consequences of RH for log zeta. Functional equation bounds zeta(s−c−3) by O(t^(5/4)), elementary growth in strip bounds zeta(s−c−2) by O(t), remaining zeta bounded; denominator degree5 gives absolute integrability and vanishing horizontals. Residues at c+4,c+3 exactly A,B above (zeta(0)=−1/2). Error S=O(X^(c+9/4+epsilon)) proves target. Unconditionally shifting only to Re s=c+5/2+epsilon gives weaker R bound O(X^(c+13/2+epsilon)); the difference of quarter power is the RH target.

## Integer knots, including one side
Sum_{n<=X}w_c(n)<<X^(c+4) directly by summing d^(c+3) first and bounding sum_{e,f} e^(-2)f^(-c-4). Thus R''(X)=12 sum w_c(n)(X−n)^2 << X^(c+6), including across integer joins. Same derivative bound for main terms. On [N,N+1], linear interpolant of actual residual differs by O(X^(c+6)), smaller than target X^(c+25/4+epsilon). The interpolant uses nonnegative weights; hence either one-sided integer bound transfers to all real X, with no false sign reasoning. Alternatively four adjacent square knots by quartic derivative R''''=24 sum w give interpolation error O(X^(c+6)) as their spacing is O(sqrt X), for the two-sided version.

## Converse and pole cancellation
For Re s>c+4, integral_1^infty S(X) X^(−s−1)dX =24 W_c(s)/[s(s+1)...(s+4)]. The residual after two main terms has transform analytic for Re s>c+9/4+epsilon if two-sided estimate holds. For one-sided, fix epsilon and subtract residual from a sufficiently large multiple X^(c+9/4+epsilon), or add residual to it, making nonnegative function beyond finite X. Landau Laplace lemma for nonnegative functions: finite abscissa of convergence is a real singularity. Proof sketch: expand around a real point to the right of abscissa; derivatives of Laplace transform are alternating moments of the nonnegative measure, so analytic radius extending past abscissa would imply convergence there by monotone summation. Because W has no additional REAL pole in that half-plane (real zeta has no zero in (0,1), denominators' pole gives zero), after removing the two residues and adding a pure power no such singularity exists. Thus no complex pole beyond the boundary either.

Finally off-line zero rho with Re rho>1/2 creates denominator at s=c+2+rho/2. The only possible numerator cancellation is zeta(rho/2)=0: zeta(rho/2−1) is nonzero by functional equation since left-strip nontrivial zeros absent, zeta(c+2+rho/2) absolute region. If ALL off-line poles canceled, reflection turns rho/2 into a new zero 1−rho/2 with Re>1/2. Iterate, accumulating at 2/3, impossible. So absence of poles beyond c+9/4 for all epsilon implies RH. This is the peer's cancellation-resilient mechanism, carried by a rational nonvanishing Mellin multiplier rather than a Gaussian.

## Three archive roots
- [Common-prime Newton packets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-newton-packets-harmonic-complement-packing.md): direct integral polynomial arithmetic rather than real approximations.
- [Decimal mirror prime-gap wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/decimal-mirror-periodic-gap-wheel.md): actual discrete sample rather than a folded analogue.
- [BSD lattice jet return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-ordinary-jet-exact-lattice-return-clock.md): quartic interpolation retains the named boundary rather than losing its phase.

This is an exact integer target for future RH attempts: improve unconditional exponent c+6.5 to c+6.25 using prime-divisor weights, or establish either one-sided inequality. Neither bound is proved here unconditionally.
