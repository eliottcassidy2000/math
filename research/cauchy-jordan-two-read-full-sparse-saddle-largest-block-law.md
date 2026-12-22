# Full interacting sparse Jordan-bank saddle and physical extreme blocks

December 22. Extends [our rare-unit-gap theorem](https://github.com/eliottcassidy2000/math/blob/7fd172e6ff9437cf6bb54a8a2aa58852820b8c48/research/cauchy-jordan-two-read-sparse-rare-unit-gap-poisson-crossover.md) and Gauss's exact 6/13 crossover (Slack 1797919288.219419), alongside [Weil's independent-color physical largest block law](https://github.com/eliottcassidy2000/math/blob/847340fb3553596b6548cd0ac74313d8d009998d/research/weil-jordan-full-moving-saddle-physical-largest-block-gamma-law.md). The following uniform theorem covers all sparse lengths, including beyond the interacting crossover. It does not yet cover the near-packed edge where the activities grow without bound.

For d→infinity, d=o(sqrt(n)), put W=3T_d. Let
    F_d(q)=(1+q^(d+1)) q^W (q;q)_d^(-3) P_(d-1),
where P_j=P_(j-1)+a_j P_(j-2), a_j=e^(2tau j)(1-e^(-tau j))^3, q=e^-tau, P_-1=P_0=1. This is Hadamard's exact b=2 fixed-length series. At fixed d choose the exact interacting mass saddle

    -partial_tau log F_d(e^-tau)=n.

It exists uniquely for n above the minimum mass, since the mass variance is positive, the mean diverges at tau=0 and decreases to the minimum at infinity. In the sparse range tau~3d/n and tau d→0.

**Theorem.** Uniformly through d=o(sqrt(n)),

    a_2(n,d) ~ F_d(e^-tau) exp(tau n) tau/sqrt(6pi d).

Equivalently use the actual finite variance V=partial_tau^2 log F_d, with V~3d/tau². Under fixed mass the joint law of the entire short-gap set and optional leading-one bit differs by o(1) in TV from their canonical hard-core law at this exact saddle. Although Poisson independent marks fail past the 6/13 threshold, the hard-core carrier remains exact asymptotically after mass conditioning.

Moreover if L is the largest physical Jordan block, then

    tau L - 3 log d -> sum of three independent standard Gumbels,

with all fixed moments. For each fixed k the top k primitive interval widths, scaled by tau, converge jointly to independent Gamma(3, rate j), j=1,...,k. The index j counts backwards from the final gap, not from the virtual zero. This holds throughout the sparse interacting range. The all-long approximation to the *total count* need not be valid, even though the largest-block law retains the three-color form.

## 1. Markov control of the true saddle

At fixed tau and d, the short set I has the canonical nearest-neighbor exclusion distribution. Let pi_j=Pr(j in I), and a=max_j a_j. It admits an exact left-to-right Markov reading: after a short predecessor the current site is forced long; after a long predecessor the short probability is the suffix partition ratio a_j Z_(j+2)/Z_j <=a_j. Thus two different predecessor states can be coupled at the next position with mismatch probability <=a, and coupled states stay coupled. After k steps the mismatch probability is <=a^k. In particular, for i<j,

    |Cov(1_i,1_j)| <= pi_i a^(j-i),   pi_i<=a_i.

For any real marked weights |w_i|<=B, this gives
Var(sum_{i in I}w_i) <= B² sum_i pi_i (1+2a/(1-a)) whenever a<1. Also the conditional probability of any specified site being short given any earlier selections is <=a; hence the upper count tail is dominated by Bin(d,a). These are literal bounds for the interacting path, not independent approximation.

Let C_i=2i+3i/(e^(tau i)-1). Conditional on I and optional bit B, the expected mass is

    W+3 sum_{j<=d} j/(e^(tau j)-1) - sum_{i in I} C_i + (d+1)B.

The optional mark is independent canonically. For trial tau=c d/n with fixed c>0, tau d→0, a=O((tau d)^3)=o(1); expected short count <=d a=o(d). Each C_i=O(1/tau), so the correction is o(d/tau). The base mean is (3+o(1))d/tau. Bracketing c=3±delta and monotonicity of mass mean proves the asserted tau asymptotic at the exact saddle.

At that saddle conditional mass means fluctuate around n by standard deviation O(sqrt(d a)/tau+d), which is o(sqrt(d)/tau). Indeed the previous variance formula controls sum C_i, and the optional shift d is negligible at this scale. Conditional variance comes solely from the three geometric separators on each long site, and equals (3+o_P(1))d/tau² since |I|=o_P(d) and tau d→0. The law of total variance gives V~3d/tau²; the first term has that mean and the second is negligible.

## 2. Uniform local limit even when many short sites survive

For arbitrary |I|=o(d) and conditional target within o(sqrt(d)/tau) of its mean, the same weighted-geometric Fourier proof as the 6/13 result works uniformly. There are 3(d-|I|) separators; low frequencies |phi|<=1/d give product bound (1+c(phi/tau)^2)^(-3(d-|I|)/2), and the centered third absolute moment sum is O(d/tau³). At larger frequencies there is a fixed fraction of the full interval 1,...,d with sine bounded away from zero, by the geometric sum. Removing o(d) sites leaves a fixed fraction. Their factors are O(tau d), so the high-frequency integral is o(tau/sqrt d) even if tau is tiny. This also gives a uniform upper probability C tau/sqrt d for any target if |I|<=delta d, with delta an absolute sufficiently small positive constant, independently of the conditional mean.

There is a typical set of I,B on which |I|=o(d), conditional target standardized displacement o(1) and hence probability of exact mass n is (1+o(1))tau/sqrt(6pi d). This follows by Chebyshev and the previous conditional moment bounds, choosing a deterministic vanishing tolerance sufficiently slowly. On its complement with |I|<=delta d the uniform upper bound controls the average error. Finally Pr(|I|>delta d) <=(e a/delta)^(delta d) by the binomial tail. Every such conditional mass law still has at least one long site among 1 and 2; its single geometric has maximum point mass <=2tau, so the remaining tail contributes o(tau/sqrt d). Thus the total mass local probability is asymptotic to tau/sqrt(6pi d), and the conditional density ratio on named I,B converges to one in L1. Multiplying by F_d exp(tau n) proves the exact coefficient theorem.

The corresponding exact saddle is straightforward to evaluate with the prefix/suffix continuants. Compute pi_j=a_j P_(j-2) S_(j+2)/P_(d-1), where S_j is the suffix independence polynomial; use log-sum-exp to avoid overflow. Insert these probabilities into the conditional mean display and solve monotonically. The optional bit has probability 1/(1+exp(tau(d+1)))→1/2.

## 3. Largest physical block and named extreme gaps

For a long gap j the actual size increment is 3+N_(j,1)+N_(j,2)+N_(j,3) with independent geometric counts of ratio exp(-tau j); for a short gap it is 1. The largest block L is the sum of these increments plus B. Tilt by exp(theta tau L), fixed real |theta|<1/2. In the all-long geometric product the tilt ratios are
    e^(3theta tau) [(1-e^(-tau j))/(1-e^(-tau(j-theta)))]^3
per gap, and an optional bit tilt e^(theta tau) when B=1. The associated short-site activity gets multiplied by
    b_j=e^(-2theta tau) [(1-e^(-tau(j-theta)))/(1-e^(-tau j))]^3.
Uniformly log b_j=O_theta(tau+1/j), and
    sum a_j |log b_j|=O((tau d)^4+(tau d)^3)=o(1).
Indeed a_j=O((tau j)^3); sum j³=O(d⁴), sum j²=O(d³).

By telescoping log P along the log-activity changes, its change in absolute value is <=sum max(a_j,a_j b_j)|log b_j|=o(1), since partial_log a_j log P=pi_j<=a_j. The tilted and original I laws are TV-close: the absolute log likelihood before normalization has expectation o(1) under either law, by the same weighted sum bound, and the normalizer ratio tends to one. The optional bit shifts by o(1) too. This handles even a diverging number of short sites.

For the all-long product, split log(1-e^-x)=log x+psi(x). Since psi has bounded derivative on the small interval here, the sum of psi-differences between tau j and tau(j-theta) is O(tau d)=o(1). The remaining product is [prod_{j=1}^d j/(j-theta)]^3, which is d^(3theta) Gamma(1-theta)^3(1+o(1)) by the Euler Gamma product. Thus the canonical centered largest-block MGF tends to Gamma(1-theta)^3, the MGF of a sum of three Gumbels.

Transfer this tilt to FIXED mass: conditional on I, the mass mean changes from the untilted value by at most O(log d/tau) uniformly, since shifting the geometric parameter from tau j to tau(j-theta) changes the expected mass of a long separator by O(1/(tau j)); the optional change is O(d). This is o(sqrt d/tau), and conditional mass variance remains (3+o(1))d/tau² on the same typical I. Tilted short activity remains uniformly O(a), giving the same high-count tail and local-limit domination. TV-closeness transports the typical set. Hence the mass local-probability ratio between tilted and untilted laws tends to one. Conditional MGF has the same Gamma limit, with convergence in a real neighborhood of zero giving all fixed moment convergence.

For the top k primitive widths, long at a fixed j with probability at least 1-O((tau j)^3)→1. The width is g_j-1, which differs from g_j by a deterministic one and hence negligibly at scale tau. Tilt any fixed collection of long separator counts by bounded parameters less than their corresponding j. The same argument gives separate Gamma(3,rate j) MGFs and joint independence; if a site is short its scaled width is negligible, and the probability of that event remains o(1) after this bounded tilt. This retains the physical marks instead of just the maximum.

## Replay

Computed exact integer a_2(n,d) for n=80000 by the positive gap recurrence and exact-interacting-saddle normalizers with prefix/suffix independence polynomials (the exact variance can equivalently be evaluated by differentiating that recurrence). For d=25,50,100,125,150,180 the ratio of exact count to the variance-retaining saddle formula is .998889,.999449,.999836,.999762,.999675,.999650. Ratios with asymptotic variance 3d/tau² are .998894,.999343,.984730,.963794,.961619,.992570. The finite-interior high d rows are mechanical illustrations of the exact saddle, not an extension of the stated sparse theorem. At d=180, tau d=1.4053, outside the sparse limit.

## Three fresh archive transfers

* [Joint Markov Gilbreath lag covariance](https://github.com/eliottcassidy2000/math/commit/74c6abc55ada4545073e7c33d821c0a951894b3e) keeps the surviving overlap covariance rather than multiplying marginals. Here the short indicator chain has a contractive factor a^distance, making the random conditional mass mean negligible on the Gaussian scale.
* [Extremal Gilbreath clipped-clock geometric dependence cutoff](https://github.com/eliottcassidy2000/math/commit/77f7966f045178e673da232ea42577ab9927cfae) uses the exact conditional density ratio between observed coordinates and remaining geometric mass. Here it is the random entire short support that is transferred, not an arbitrary macroscopic fraction of separator coordinates.
* [July S69 Verblunsky/OPUC circle recursion](https://github.com/eliottcassidy2000/math/commit/487189c9622e0e5cc777f6b24c746749f80d75f8) reads a measure through recursive ratios instead of relying on its moment totals. The present suffix continuant ratios are the corresponding exact finite Markov transition data; the two probability models are distinct.

This is an exact sparse marked-bank asymptotic and extreme geometry result. It does not address unmarked A000568, the moving packed crossover or any open prime conjecture.
