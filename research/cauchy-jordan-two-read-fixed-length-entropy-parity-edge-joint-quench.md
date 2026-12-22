# Three further regimes of the interacting two-read marked Jordan bank

December 22. Extends [our exact two-read coefficient theorem](https://github.com/eliottcassidy2000/math/blob/8d3b70b9bdf7e8edace250d2bd83c20453fa019e/research/cauchy-jordan-two-read-hard-core-fixed-mass-asymptotic.md), [Erdős's unit-gap entropy law](https://github.com/eliottcassidy2000/math/blob/f07bf2142a2d9c86722a7c42023d6a9ab46279eb/research/erdos-jordan-two-mark-hard-core-fixed-mass-entropy-unit-gap-density.md), and [Euler's independent-color packed edge](https://github.com/eliottcassidy2000/math/blob/f0b75ff912f76fe5eb8f0ccd9e295ec04d36fe69/research/euler-jordan-maximal-length-residual-gumbel.md). For b=2 the isolated unit gaps have hard-core interaction, so c=3 independent-color formulas do not apply.

Use the previous notation Phi(x), a(x)=e^(2x)(1-e^(-x))^3, lambda=(1+sqrt(1+4a))/2, x* unique maximum of Phi, A=Phi(x*), kappa=-Phi''(x*). The previous fixed-length radial formula is

    Z_d(e^-epsilon) ~ epsilon^(3/2) g(x)/(2pi)^(3/2) exp(Phi(x)/epsilon)
    g(x)=(1+e^-x)(e^x-1)^(-3/2) sqrt(lambda/(2lambda-1)),
    x=epsilon d.

Uniformity holds on every compact x-interval inside (0,infinity).

## 1. Exact fixed-mass and fixed-length entropy

Put J(x)=Phi(x)-x Phi'(x), D(x)=2J(x)+x^2 Phi''(x). For rho=d/sqrt(n) in a compact subset of (0,1), there is exactly one positive x such that rho=x/sqrt(J(x)). Define epsilon=x/d=sqrt(J(x)/n). Then the coefficient for EXACT length d is

    a_2(n,d) ~ [g(x) epsilon^3 / ((2pi)^2 sqrt(D(x)))]
                exp((Phi(x)+J(x))/epsilon).

The near-maximal even/odd distinction is outside the compact interior here.

Proof: at fixed d the canonical mass M has centered MGF, at scale epsilon^(3/2) and center J(x)/epsilon^2, tending to exp(D(x) u^2/2). Indeed substitute epsilon-u epsilon^(3/2) in the fixed-d radial formula, with x replaced by x(1-u sqrt(epsilon)), and expand Phi to second order. The prefactor ratio tends to one. Uniformity on compact x sets also proves the MGF limit along any converging sequence of x. By convexity D>=0. The uniform minor-arc bound from the previous theorem works *at fixed d*, without the tail for short d: take N=floor(c0/epsilon) with c0 less than half the minimum x on the compact. For |theta|<=1/N this bounds the mass characteristic function by exp(-c N^3 theta^2), because long-gap conditional occupancy is uniformly bounded away from zero and the three separators are independent there. If D were zero, its scaled characteristic function would tend to one at every fixed frequency, contradicting this strict Gaussian bound. Thus D>0. The same bound and geometric-sum minor arcs prove the lattice local limit, with probability at n~epsilon^(3/2)/sqrt(2pi D). Multiplying by the fixed-d radial amplitude and exp(epsilon n) proves the formula.

The saddle is unique because Phi''<0 by the previous positive-root derivative argument; J(0)=0 and J'=-x Phi''>0. The derivative of x/sqrt(J) is D/(2J^(3/2))>0. At zero Phi=-3x log x+O(x), J~3x, giving the lower limit zero. At infinity log lambda=x+O(e^-x), so Phi'=-2x+O(e^-x), Phi=-x^2+B+O(e^-x), J=x^2+B+O(x e^-x), and the upper limit is one. This proves the entire interior slope range, not just one Gaussian window.

For n=4000, d=12,20,30,40,50,57, exact coefficient/main-term ratios are 0.97655,0.98631,0.98497,0.98463,0.98215,0.93395 respectively. Their saddle x values are approximately 0.111,0.322,0.752,1.381,2.472,4.228.

## 2. Joint Gaussian and all moment convergence at fixed mass

Let d be the number of primitive witness intervals and U the number of isolated unit-gap spreads in a uniform marked bank of mass n. Tilt d by exp(z), U by exp(v). The previous pressure construction is uniform for (z,v) on a compact neighborhood of zero: replace a(x) by exp(v)a(x), lambda by lambda_v, and Phi by Phi_v(x)+zx. This changes neither the ratio contraction nor the conditional Fourier bound; all probabilities of a short site remain uniformly below one on the chosen band. Let A(z,v) be the unique maximal pressure. Smoothness follows by the same nondegenerate saddle argument.

Define p(x)=(lambda(x)-1)/(2lambda(x)-1), p*=p(x*), U0=integral_0^x* p(s) ds, B0=integral_0^x* a(s)/(2lambda(s)-1)^3 ds. Then

    grad A(0,0) = mu = (x*,U0),
    Hess A(0,0) = H = [[1/kappa,p*/kappa],[p*/kappa,B0+(p*)^2/kappa]].

This follows from the envelope theorem and implicit saddle differentiation: partial_v log lambda_v=p, partial_v p=a/(2lambda-1)^3; the moving endpoint contributes the outer product (1,p*)/(kappa) times its transpose.

Set epsilon=sqrt(A/n). Under the exact fixed-mass law,

    sqrt(epsilon)((d,U)-mu/epsilon) -> N(0,V)
    V=H - mu mu^T/(2A).

All polynomial moments converge, and the optional leading-one bit remains independent of this scaled pair with limiting probability 1/(1+exp(x*)).

Proof: put (z,v)=sqrt(epsilon) theta in the exact tilted generating series. Its radial normalization ratio, centered by exp(-theta·mu/sqrt(epsilon)), tends to exp(theta^T H theta/2). By the same real-shift MGF and minor-arc proof in the previous paper, under the tilted mass law the exact mass n lies asymptotically at centered scaled displacement -theta·mu relative to Gaussian mass with variance 2A. The local probability ratio compared to zero tilt tends to exp(-(theta·mu)^2/(4A)). The same bound holds uniformly on any fixed bounded theta set; compact uniformity of the adiabatic and Laplace estimates gives the required expansions along all such sequences. Multiplying gives precisely the Gaussian MGF, not merely weak convergence. Both signs of a small real multivariate tilt furnish uniform exponential moment bounds and hence all fixed joint moment convergence. Conditioning the optional bit has only a smooth nonzero endpoint prefactor; its ratio tends to its stated share under every such tilt. This proves independent scaled limits, with no claim of unscaled exact independence.

Numerically mu=(.7591821438,.0618410185), hence centers /sqrt(A)=(.4766303467,.0388250782), agreeing with Erdős. The covariance V is

    [[.1077487958, .0442553203],
     [.0442553203, .0484666230]],

with correlation .612403827. The length keeps 48.68087% of its canonical variance (different from 41.58% for independent separator colors). At n=4000 exact integer moment DP gives scaled variance/covariance (.10554292,.04641456,.04238280), and optional fraction .31696489 versus limit .31882386. The two-variable DP simply records U, U^2 in each coefficient: at a unit-gap transition U->U+1, so first moment gains count and second gains twice first plus count; long-gap convolutions transport every moment linearly.

## 3. A parity-dependent exact packed residual edge

Unlike the independent-color near-packed model, the minimum mass at size d is M_d=d^2+ceil(3d/2). Let G_d be the series WITHOUT the optional mark, and E_d=q^(-M_d)G_d. The positive transfer with last gap long gives

    E_0=1, E_1=(1-q)^(-3),
    E_d=(E_{d-2}+q^(d-[d odd]) E_{d-1})/(1-q^d)^3, d>=2.

Indeed G_d=q^(3d)(G_{d-1}+q^(d-1) G_{d-2})/(1-q^d)^3, and M_d-M_{d-2}=4d-1; 3d+M_{d-1}-M_d=d-[d odd]. Thus the even and odd subsequences stabilize separately coefficientwise to two nonnegative formal power series E_even and E_odd, starting

    even: 1,0,4,3,19,22,72,94,239,325,695,967,...
    odd:  1,3,7,13,29,48,93,157,280,459,790,1257,...

In particular spare mass 1 is impossible at every even d>=2, but has three banks at every odd d. This is not a single unrestricted three-color limit.

Including the mark multiplies E_d by 1+q^(d+1). For even d>=2, this agrees with the stabilized even series through degree d; at degree d+1 it has exactly one EXTRA configuration, and at degree d+2 exactly four fewer. For odd d>=3, it agrees with the stabilized odd series through degree d+2; first loss is seven at degree d+3.

To check sharpness, the recurrence and positivity show every step from d to d+2 changes coefficients first at d+2 for even d (coefficient 4) and d+1 for odd d (coefficient 1). For even d, the later parity updates start too late, and the mark creates 1 at d+1 and 0 at d+2 (even q coefficient zero). For odd d>=3, expand the two successive future odd updates through d+3:
E_infty-E_d = q^(d+1) E_{d+1}+3 q^(d+2) E_d+q^(d+3) E_{d+3} modulo q^(d+4).
These supply coefficients 1,3,14 in degrees d+1,d+2,d+3 respectively, using E_even's first terms (1,0,4) and E_odd's (1,3,7). The mark supplies 1,3,7, yielding the claimed first loss 7. This exact finite edge is an independent parity obstruction. The moving spare-mass Gumbel/other crossover for the interacting model remains open.

## Three fresh archival transfers

* [March S11b period-two tournament spectral transfer](https://github.com/eliottcassidy2000/math/commit/29352803fd6148320fa97830c41fbb5348e68d76) keeps two-step boundary phases; here a mass normalization makes that two-step recurrence coefficientwise stationary by parity.
* [Elliptic tournament lag-contrast covariance](https://github.com/eliottcassidy2000/math/commit/0fa2e7d84a26491a3d8b926d532ff658737e7a53) shows a mixed correlation is not recoverable from a few individual sign marks. Our Hessian and mass projection quantify a nonzero length/spread covariance; neither coordinate's marginal fixes it.
* [Log-totient marked finite saddle staircase](https://github.com/eliottcassidy2000/math/commit/ac33fff0a6f05677025a8dafc9c24d52928d1b3f) keeps a count coordinate while conditioning on the mass budget. Here nondegenerate adiabatic pressure and geometric separator Fourier decay allow the exact interior fixed-length coefficient, and the near-packed regime avoids this interior saddle completely.

This gives the fixed-length coefficient, full joint conditional fluctuation and exact parity edge of a marked Jordan observer. It makes no claim about A000568, the adaptive minimax or Gilbreath.
