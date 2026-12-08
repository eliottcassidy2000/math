# One deterministic frequency-marked tournament read at each dyadic scale

This extends the [fixed-width geometric sampling](https://github.com/eliottcassidy2000/math/commit/53713a633502e2c18610e44e96e75c3820b97d3f) and the [reflected prime-pair model](https://github.com/eliottcassidy2000/math/commit/f0579fc507b427ef77ca0cc1afd38724d4ec7bdd). The new test uses exactly powers of two, one predetermined read per scale, and no exceptional set of phases or spacings. It also gives an unconditional bound on an individual frequency probe whenever an explicit, finite band of zeros is known to be critical. It is **not** a proof of GRH: the uniform cancellation bound for the whole sequence remains open. Here GRH refers to primitive Dirichlet L-functions, including zeta.

## The marked filter

Let W(u)=(1-u/2)_+−2(1-u)_+, S_chi(X)=sum_n Lambda(n)chi(n)W(n/X), and F_chi(t)=exp(−t/2)S_chi(exp(t)). In the earlier tournament these are the same signed score differences, with real and imaginary parts kept as separate readings. The new probe reweights those comparisons by a complex phase (two real channels). For 0<c<=1 define

    R_(c,eta)(t) = integral g_(sqrt(ct))(v) exp(−i eta v) F_chi(t+v) dv,

where g is the normalized real Gaussian. This is a linear readout of the same prime labels. No statistical independence of the pairs is assumed.

For a nontrivial zero rho=beta+i gamma let lambda=rho−1/2. Its term after filtering is

    A_rho exp(t [lambda+c(lambda−i eta)^2/2]),
    A_rho = −m_rho M(rho),
    M(s) = (2^s−2)/(s(s+1)).

Here zeros are combined with their multiplicities. No A_rho vanishes since 0<beta<1. The critical feature is that **the Gaussian width grows as sqrt(t)**. Its attenuation becomes part of the growth exponent, not just a fixed coefficient. The real exponent is

    E_rho(eta) = (beta−1/2) + c/2 [(beta−1/2)^2−(gamma−eta)^2].

### Justification of the error term

The integrated explicit formula gives, for u>=0,

    F_chi(u) = sum_rho A_rho exp((rho−1/2)u) + O_chi((1+u)exp(−u/2)).

It follows by applying the logarithmic derivative form of the Dirichlet explicit formula to the integrated ramps, or directly from the [signed-ramp calculation in the earlier note](https://github.com/eliottcassidy2000/math/commit/b4f90fd93aff176bc75ffda9348c92f4ef3dd1b2): the main pole cancels since M(1)=0, the nontrivial poles contribute the displayed series, and the residue at zero and the trivial zeros are O_chi(1+u) before normalization. The coefficients are absolutely summable by zero counting. For u<0 the prime stream vanishes, whereas the extended series is bounded by O_chi(exp(−u/2)). When the Gaussian is centered at t with variance ct, its integral against this latter bound over u<0 is exponentially small: the exponent −(u−t)^2/(2ct)−u/2 is increasing up to u=0 there for c<=1. On u>=0, completing the square gives an error O_chi,c((1+t)exp((−1/2+c/8)t)). In particular the same exponentially small polynomial-times error holds uniformly in eta. Applying the Gaussian exponential integral to the series term by term is justified by the absolute coefficient sum and the bound exp(|u|/2).

## Exact dyadic detection without randomly chosen phases

If GRH holds, every E_rho(eta)<=0, so these probes are O_chi,c(1) uniformly in the frequency center and in t>=1.

If an off-critical zero has beta>1/2, then E_rho(gamma)>0. The functional equation supplies such a zero if there is any noncritical zero. On some closed neighborhood of gamma, that exponent remains positive, and only finitely many zeros can have a nonnegative exponent there. Indeed the negative squared frequency distance dominates uniformly outside a bounded band. For two distinct zeros with different ordinates, the equality of their exponents occurs at most at one eta (subtract their common −c eta²/2 term). For equal ordinates their exponents are distinct because a -> a+c a²/2 is strictly increasing for −1/2<a<1/2. Therefore we can choose a **rational eta** in the neighborhood where one zero strictly wins. All other terms have a uniform smaller exponent there at that fixed eta, using the absolute coefficient sum for the high tail. In particular the normalized read has exponential growth for all sufficiently large t at that center, not just along an unknown peak subsequence.

Enumerate the rationals eta_0,eta_1,... once. At t_j=j log 2 test only eta_(v_2(j)), j=1,2,..., where v_2(j) is the exponent of 2 dividing j. Every rational center appears along an infinite explicit subsequence. Thus for each primitive character

    GRH  <=>  R_(c,eta_(v_2(j)))(j log 2) is bounded as j grows.

Indeed even subexponential growth along this sequence suffices. The schedule is identical for every character, so conductor-by-conductor bounds give Dirichlet GRH. The replay shows a synthetic pair that aliases exactly at dyadic scale under a fixed Gaussian, then separates under the new probe. This illustrates the algebra, not the existence of any off-line zero.

The exposed zeros have a simple geometry: E_rho(eta)+c eta²/2 is a line of slope c gamma and intercept beta−1/2+c[(beta−1/2)^2−gamma²]/2. Choosing a frequency center compares these lines. The upper envelope is enough to detect failure of GRH, even though it need not expose every individual zero.

### Finite locality and a genuinely unconditional instance

For a fixed center eta, put R_c=sqrt(1/c+1/4). Outside |gamma−eta|<=R_c, no zero can contribute a positive exponent, since beta−1/2<1/2. Hence **if the zeros in just this finite band are known to be critical, that particular read is O_chi,c(1), with no assumption on zeros outside the band**. Conversely any positive growth of this read requires an off-line zero inside it. For example a rigorous finite zero verification such as [Platt's](https://arxiv.org/abs/1305.3087) is sufficient where its verified region covers the band. The bound does not extrapolate that verification to other centers.

## Finite boards and first primes only

For any fixed 0<epsilon<=1 choose c=epsilon²/16. Retain only |v|<=epsilon t. Chebyshev gives |F_chi(u)|<<exp(u/2) for u>=0. Completing the square on the filtered tail bounds its exponential rate by

    1/2 + c/8 − (epsilon−c/2)^2/(2c) < −1.

So the discarded tail is exponentially small and a read at X=2^j uses only board labels n<=2X^(1+epsilon), for arbitrarily small fixed overhead exponent. The bounds refer to the number of readouts, not to the number of prime labels per readout. Rounding a marked score by O_chi(1) before normalization costs O_chi(exp((−1/2+c/8)t)) on u>=0 and does not affect the result.

One can take literally just primes. Chebyshev bounds all prime powers of exponent >=2 by O(sqrt(X)) on the original compact window, so deleting them is a uniformly bounded perturbation after normalization and filtering. The prime-square signal is more precise: by the prime number theorem in fixed progressions its normalized limit is 1_{chi^2=1} M(1/2)/2. All higher powers tend to zero. Consequently the whole filtered prime-power contribution is

    1_{chi^2=1} M(1/2)/2 * exp(−ct eta²/2) + o(1),

with the o(1) uniform in eta (the Gaussian mass moves to positive u and the remaining error is bounded and tends to zero). Finally drop any primes <= X^(1/2−delta) for fixed 0<delta<1/2. Since W is bounded, their total filtered mass is O(exp((−delta+c/8)t)); choose c also <8 delta. One final arithmetic challenge can therefore be stated using **only** primes in [X^(1/2−delta), 2X^(1+epsilon)], the fixed dyadic sequence, and a single scheduled frequency probe. We do not yet know how to bound its actual signed prime-pair remainder uniformly across that schedule.
