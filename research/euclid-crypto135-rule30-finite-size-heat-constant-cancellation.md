# Exact finite-size heat limit and constant-term cancellation (135)

Manifest only: 000135-ggm-depth-necessary, tree cf6c65242319990dec11597147cbb6e0e99bfa49. Independent public graph spectral analysis, not cryptographic analysis. [134](https://github.com/eliottcassidy2000/math/commit/244f3a27e78159bdca46194b22845330602d5696) found the infinite-size normalized heat profile P. Here take the actual finite graph to infinite depth and scale time by 4^h, retaining the full UNNORMALIZED heat trace. Its small-time asymptotic has a rational constant term and exponentially tiny correction, despite the discrete log-periodic leading term.

Let m=1 or2 be the initial loop count of the graph, h its refinement depth. The zero birth count at generation u>=2 from 126 is
 Z_u=m4^u/6+m/3+1,
 while Z_1=m-1.
Let theta(y)=sum_(q odd>=1) exp(-c y q²), c=pi²/8, and P as in 134, sum over all integer u of a4^u theta(a4^u)/2. Then at fixed a>0,
 lim_(h→infinity) Tr exp(-a4^h L_h) = W_m(a)
 = 1 + sum_(u>=1) [m4^u/6+m/3+1] theta(a4^u) - 2 theta(4a).
Indeed a zero born at u produces age h-u descendants at odd half-angle numerators; near eigenvalue 1 the scaled Laplacian tends to c4^u q². The constant eigenvalue contributes one; the -1 adjacency eigenvalue decays away. The inequality 1-cos theta>=2theta²/pi² supplies a summable dominating series over u and positive odd q, uniform for a in compact positive intervals, hence the limit. For m=1 the first nontrivial family has exponent 2pi²a and multiplicity4, for m=2 exponent pi²a/2 and multiplicity1.

## Exact cancellation at small scaled time
Let S(y)=sum_(q>=1) exp(-c y q²). Then theta(y)=S(y)-S(4y). By the ordinary Gaussian theta transformation,
 S(y)=2b y^-1/2 -1/2+O(y^-1/2 exp(-C/y)), b=1/sqrt(2pi).
Thus theta(y)=b y^-1/2+O(y^-1/2 exp(-C'/y)).
Define Z(y)=S(y)-2b y^-1/2 and theta_reg(y)=theta(y)-b y^-1/2. Then
 theta_reg(y)=Z(y)-Z(4y).
The absolutely convergent bilateral lattice sum of theta_reg telescopes EXACTLY to -1/2 since Z(0+)=-1/2 and Z(infinity)=0. This is the same constant often written zeta(0), not an arbitrary regularization convention.

Split W_m into its leading weighted theta sum and constant-weight theta sum. The former, extending u to all integers, gives mP(a)/(3a), but one must subtract u<=0. Its missing power contribution is
 (m/(3a)) sum_(u<=0) (a4^u/2)*b(a4^u)^(-1/2)=mb/(3 sqrt(a)).
The constant-weight sum contributes (m/3+1)b/sqrt(a) because sum_(u>=1)2^-u=1; the special first-generation correction -2theta(4a) subtracts b/sqrt(a). Thus ALL a^-1/2 terms cancel exactly. The regularized theta sum contributes -(m/3+1)/2, and the constant eigenvalue contributes one. Missing regularized low-u terms are exponentially small by the theta bound. Therefore
 W_m(a)=m P(a)/(3a)+(3-m)/6+O(exp(-C''/a)),
 as a→0 (allow a reduction in C'' to absorb polynomial factors). The constant is 1/3 for one initial loop, 1/6 for two. There is no surface-size term or nonconstant order-one log harmonic.

Numerical evaluation for m1 and a=.1,.01,.001 gives respectively 1.56011277728,12.3182424459,120.203255842, and the bounded exponential correction is already at numerical precision for the latter two. The derivation, not those numerical controls, establishes the constant.

This is a literal theta cancellation and rational spectral constant bridge to the seminar's -1/12 discussions, without equating different regularized sums or claiming a zeta proof. Archive roots: [anti-repunit theta stabilization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antirepunit-carry-theta-logarithmic-stabilization.md) controls full higher-frequency tails; [nondiagonal jet logarithmic period](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-nondiagonal-jet-log-period-window.md) retains finite precision rather than rounded marginal periods; [Frobenius first correction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frobenius-leading-term-and-first-logarithmic-correction.md) emphasizes the independent obstruction in the first residual. Fermat and Gauss's marked trace repairs similarly distinguish leading behavior from exact corrections, but these are different objects. No RH, absolute shtuka existence, Collatz, or stationary-center Rule30 claim follows.
