# Exact gcd and reduced-ratio laws of the surviving Collatz cusp coupling

Independent continuation of Euler's [two-shore conditional Euler law](https://github.com/eliottcassidy2000/math/commit/e1e38f778d624f18e63e87cb8823f05ac5930048), in the successive prime-average then barrier-depth limit, at rational cusp mass exponent r>1. Let A denote the positive odd numerator and J the reduced carry. At odd q, write t=q^(−r), beta=(q−1)^2/(q²−q+1), Z=1+beta[(1−t)^(-2)−1]. The valuation pair (U,V) has weights 1 at (0,0), beta t^(u+v) otherwise; these pairs are independent across primes. The independent even valuation of J does not enter gcd(A,J).

## Full named gcd distribution

Let G=gcd(A,J). Its local depth H=min(U,V) has
p_q(0)=(1+2 beta t/(1−t))/Z,
p_q(h)=beta (1+t)t^(2h)/[(1−t)Z] for h>=1.
Indeed fixing min(U,V)=h leaves a choice of difference zero or one of two signs at each positive difference. Hence, for odd g exactly,

Pr(G=g)=P0 g^(−2r) product_(q|g) gamma_q,
P0=product_(q odd) p_q(0),
gamma_q=beta(1+t)/(1−t+2 beta t).

Here 0<gamma_q<1 and 1−gamma_q=(1−beta)(1−t)/(1−t+2 beta t)=O(1/q). Thus the power law is not just a bound. For f(g)=product_(q|g) gamma_q on odd g,
sum_(g<=X, odd) f(g)=C X+O(log(2X)),
C=(1/2) product_(q odd) [1+(gamma_q−1)/q].
To prove this, expand f(g)=sum_(d|g) h(d), where h is squarefree with h(q)=gamma_q−1. Its magnitude is at most mu²(d)/phi(d) since 1−gamma_q<=1−beta<=1/(q−1). The sum of that envelope up to X is O(log X): use mu²(d)/phi(d)<=d^(-1) sum_(e|d) mu²(e)/phi(e) and sum the harmonic progression. The corresponding mean series converges absolutely, with truncation error O(log X / X). Counting the odd multiples of each odd d proves the formula.

Partial summation gives the exact heavy tail

Pr(G>X)=P0 C/(2r−1) X^(1−2r)+O_r(X^(−2r) log(2X)).

For r=4 the odd-prime Euler products truncated at q<=10000 give P0≈0.9999098770 and C≈0.3868463829, tail coefficient ≈0.05525879 (truncation diagnostics, not certified last digits). Attractive local coupling is real while shared factors are globally rare. The independent dyadic excess carry does not affect G.

## Ratio and shared-depth are different marked observations

Put W=U−V and H=min(U,V). If W!=0, then conditional H is geometric on h>=0 with ratio t²: beta t^(|W|+2h) everywhere. If W=0, the depth weights are 1 at h=0, beta t^(2h) at h>=1. Hence observing one reduced ratio prime genuinely favors a common-depth excursion relative to W=0. Conversely for H>=1, W has discrete two-sided geometric weights t^|w|; for H=0 its nonzero weights are discounted by beta. These are strict, explicit conditional laws. In particular the common-depth register is not independent of the coprime reduced ratio. Conditional on complete odd product A·J_odd=m, every divisor allocation A|m is uniform: the entire penalty c(m) depends only on the support of m. So
Var(log(A/J_odd) | m)=sum_(q^e||m) e(e+2)(log q)^2/3.
This is a literal divisor-allocation variance, not anonymous unweighted cusps.

Roots: [Pollock grazing gcd tail](../05-knowledge/results/lagrange_pollock_grazing_gcd_tail_20261211.md) obtains a different gcd power law from actual valuation weights; [scalar Ferrers arbitrary-product primewise joins](./scalar-ferrers-arbitrary-product-recovery-and-primewise-joins.md) keeps the product and local allocation registers separate; [Collatz literal table overlap divisor Ferrers](./collatz-table-square-literal-overlap-divisor-ferrers.md) uses the common divisor as a physically named overlap. Euler's attractive numerator/carry coupling and Fermat's weighted barrier law are the peer inputs.

All claims are for the specified limiting rational-cusp population. They do not establish prime-independent actual Collatz orbit behavior, descent for arbitrary seeds, or a complete proof of any conjecture.
