# Gaussian-beta profile and asymptotic localization for the weighted Ferrers tariff

22 December 2026. Erdős #151 local star precedence model. This goes beyond the exact through-100 weighted median table (deaa365cd09fbfa61497a5ceb949acce4b6f229d), without claiming the finite balanced optimum at every order.

Let m rows have k positive signs, l=m-k negative signs, with total normalized positive mass t and negative mass 1-t, as in that result. Put x_i=t/k for the positive signs and x_i=-(1-t)/l for the negatives. Symmetrization of weights within each sign class is valid by concavity of the edit cost, so it suffices to optimize this profile. Write delta=2t-1 and sigma^2=sum x_i^2=t^2/k+(1-t)^2/l. Let F be the exact weighted absolute-deviation functional from the preceding theorem (the tariff is (1-F)/2).

The integral identity

    F = integral_0^1 E |sum_i x_i Bernoulli_i(p)| dp/p

follows directly by integrating each subset's probability: for a nonempty subset of size r, integral_0^1 p^(r-1)(1-p)^(m-r)dp=(r-1)!(m-r)!/m! = 1/(r binom(m,r)). Empty subset contributes zero.

## 1. Exact continuous profile

For delta in R and sigma>0, define

    G(delta,sigma)=integral_0^1 E|p delta+sigma sqrt(p(1-p)) Z| dp/p,
    Z standard Gaussian.

It has the exact closed form

    G(delta,sigma)=|delta|+sigma sqrt(pi/2) exp(delta^2/(2sigma^2))
                   erfc(|delta|/(sqrt(2)sigma)).

Proof: symmetry permits delta>=0. At delta=0 the integral is sigma sqrt(2/pi)*Beta(1/2,3/2)=sigma sqrt(pi/2). Differentiate under the integral; bounded derivative yields G_delta=integral_0^1 erf((delta/sigma)sqrt(p/(2(1-p))))dp. Set y=sqrt(p/(1-p)), integrate by parts, and use

    integral_0^infty exp(-a^2 y^2)/(1+y^2)dy=(pi/2)exp(a^2)erfc(a).

The latter follows by representing 1/(1+y^2)=integral_0^infty exp(-s(1+y^2))ds and integrating the nonnegative Gaussian integrand. Differentiation verifies the displayed G with the correct value at zero.

For k/m->theta in (0,1), t=.5+beta/sqrt(m)+o(m^-1/2), the scaled exact functional converges to

    sqrt(m) F -> G(2 beta, 1/(2 sqrt(theta(1-theta)))).

This continuous optimization has a unique minimizer theta=1/2, beta=0 and value sqrt(pi/2). In particular the two unequal mass shores have a genuine Gaussian-beta cost, not just a combinatorial count.

## 2. Quantitative localization at every large row count

For the global extremal tariff rho_m, we prove

    rho_m = 1/2 - sqrt(pi/(8m)) + O(log(m)/m).

Every maximizing reduced profile satisfies

    |k-m/2|=O(m^(3/4) sqrt(log m)),
    |t-1/2|=O(m^(-3/4) sqrt(log m)).

Thus all-order comparison is reduced to a sublinear band of row counts and an even narrower mass interval. Exact finite paired optimality is not established.

Proof details:

(1) F>=|delta| by Jensen in the integral. The balanced profile has F=sqrt(pi/(2m))+O(1/m) from its exact binomial formula (for odd m use the paired preceding even value). Any minimizer therefore has |delta|=O(m^-1/2).

(2) A universal lower bound F>=c sigma holds, without diffuse weight assumptions. For p in [1/4,3/4], let S=sum x_i Bernoulli_i(p) and S' an independent copy. E|S|>=E|S-S'|/2. Write T=S-S' as an independent centered sum; v=E T^2=2p(1-p)sigma^2 is comparable to sigma^2, and E T^4<=sigma^2 v+3v^2=O(sigma^4). By Hölder E|T| >= v^(3/2)/(E T^4)^(1/2)>=c' sigma. Integrate on this p interval. Hence every minimizing profile has sigma=O(m^-1/2). As t and 1-t are both bounded below, k,l>=c''m and max|x_i|=O(1/m).

(3) Apply the independent-sum mean CLT in Wasserstein distance, e.g. [Goldstein, Bounds on the constant in the mean central limit theorem](https://arxiv.org/abs/0906.5145). For X_i=x_i(Bernoulli_i(p)-p), total variance V=p(1-p)sigma^2. On the original scale the absolute-test error is at most sum E|X_i|^3/V, bounded by max|x_i| because E|Bernoulli-p|^3<=p(1-p). The shifted absolute-value test is also 1-Lipschitz. Thus the pointwise error is O(1/m) uniformly in p. Integrating p^-1 over [1/m,1] gives O(log m/m). Below 1/m the exact expected absolute sum is <=p, and the Gaussian integrand is bounded by p|delta|+sigma sqrt(p) E|Z|, so both tails cost O(1/m). We obtain F=G(delta,sigma)+O(log m/m) uniformly over all minimizing profiles and, by the same argument, over any family with both sign counts proportional to m and t near 1/2.

(4) Cauchy-Schwarz gives sigma>=m^-1/2 and G>=sqrt(pi/2)*sigma (the centered Gaussian minimizes absolute deviation). Hence the balanced-profile upper bound and this lower bound yield F_min=sqrt(pi/(2m))+O(log m/m), proving the tariff formula.

(5) In fact, since |delta|/sigma=O(1), the exact differentiable G formula, or a Taylor lower bound for the shifted absolute Gaussian on p in [1/4,3/4], gives G>=sqrt(pi/2)*sigma+c delta^2/sigma with an absolute c>0. Comparing to the balanced candidate shows simultaneously sigma-m^-1/2=O(log m/m), delta^2/sigma=O(log m/m). Thus |delta|=O(m^-3/4 sqrt(log m)). Finally the exact identity

    sigma^2 = 1/m + m(t-k/m)^2/(kl)

implies |t-k/m|=O(m^-1/4 sqrt(log m)), proving the stated sign-count localization.

The optimization is genuinely continuous across asymptotic profiles and has a unique minimizing direction. The remaining exact issues occur on the smaller lattice scale, where the Gaussian approximation alone does not distinguish adjacent sign counts.

## Three historical bridges

* [June Paley-Zygmund signed short-vector LRC](https://github.com/eliottcassidy2000/math/commit/93df6a963b0ba0366ae504dc0291e444a41ab694): reverse moment control, here applied to the symmetrized Bernoulli sum to force diffuse weights before invoking a Gaussian limit.
* [AMM12592 cross-shell capacity and q-weighted Paley spectral family](https://github.com/eliottcassidy2000/math/commit/8c5b7376729a2896dbb0d34f0ef189997426e2d5): a scalar asymptotic threshold is determined by an explicit continuous weight profile. Here the normal profile carries separate drift and variance, rather than an unmarked scalar extremum.
* [June LRC singular integral in place of an Euler product](https://github.com/eliottcassidy2000/math/commit/80586792e049a29c70d70ec8de8b754d17eeb37b): integrate the actual shared parameter after retaining its dependence. Here the beta identity replaces the finite hypergeometric sum and gives the exact erfc law.

This is an all-order asymptotic theorem for the local Ferrers edit tariff, not an unrestricted clique-transversal solution for Erdős #151.