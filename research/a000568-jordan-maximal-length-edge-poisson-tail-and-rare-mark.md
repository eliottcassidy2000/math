# Near-maximal Jordan certificate length: a Poisson tail and the rare optional mark

Extend [Euler's residual Gumbel edge](https://github.com/eliottcassidy2000/math/blob/f0b75ff912f76fe5eb8f0ccd9e295ec04d36fe69/research/euler-jordan-maximal-length-residual-gumbel.md), complementary to Gauss's sparse-length and interior entropy laws. Instead of just the first zero-tail probability, the full number of prohibited separator parts has a Poisson limit at fixed residual mass.

Fix c=b+1>=4, certificate length d, and r=n-c*d(d+1)/2 the residual dimension. Let P_c(r) count unrestricted c-colored ordinary partitions of r, and P_c^d(r) those with parts <=d. By the exact colored-bank bijection,

    a_c(n,d)=P_c^d(r)+P_c^d(r-d-1),

where negative arguments have count zero. In the critical upper edge let r->infinity and set

    tau=pi*sqrt(c/(6r)),   tau*d-log(c/tau) -> x (finite).

For a uniform unrestricted c-colored partition of residual mass r, let B count all parts strictly greater than d, with multiplicity and color. Then

    B -> Poisson(exp(-x)),

with convergence of every exponential moment. In particular the zero-tail probability gives the Gumbel factor exp(-exp(-x)) of Euler's result. The second marked term is more precisely

    P_c^d(r-d-1)/P_c^d(r) ~ exp(-tau*(d+1)) ~ (tau/c)*exp(-x).

Thus the optional mark has probability asymptotic to (tau/c)*exp(-x), not just a zero limit. In the marked-bank measure this is the rare-color first-order law. At r<=d there are no forbidden parts and the optional weight is identically zero; at the critical edge neither the interior 1/3 nor the sparse-length 1/2 mark law applies.

## Poissonization and exact-mass transfer

Put q=exp(-tau). The geometric product for ordinary colored partitions chooses independent multiplicities G_(j,k), for each color and positive part k, with Pr(G=l)=(1-q^k)q^(kl). Let S=sum kG_(j,k). Conditional on S=r this is exactly the uniform colored partition, not an approximation.

To weight the count B by y^B with fixed y>=0, modify the geometric parameter for each k>d from q^k to y*q^k; for all sufficiently small tau it is <1. The product normalizer ratio is

    prod_(k>d) [ (1-q^k)/(1-y*q^k) ]^c
      -> exp((y-1)*exp(-x)),

because c*sum_(k>d) q^k -> exp(-x), while sum q^(2k)=O(tau). This would already give the Poisson law without mass conditioning.

Under both the original and modified geometric arrays the mass mean is r+O(tau^-1 log(1/tau)), the variance is asymptotic to c*pi²/(3*tau³). Indeed the unmodified mean and variance follow by Riemann sums of k*q^k/(1-q^k) and k²*q^k/(1-q^k)^2, with integral constants pi²/6 and pi²/3. The tilt changes the mean by O(sum_(k>d) k*q^k)=O(tau^-1 log(1/tau)) and variance by O(sum_(k>d) k²*q^k)=O(tau^-2 log²(1/tau)). These changes are negligible at the mass Gaussian scale. The same holds for y=0, which deletes the tail entirely.

Both arrays satisfy a mass lattice local limit with the same constant at targets r and r-d-1. For detail, take N=floor(1/tau). The consecutive part slots between N/2 and N are unaffected by the tail tilt and have geometric parameters bounded away from 0 and 1. Their characteristic-factor modulus is bounded by exp(-C sin²(k phi/2)) for some C>0. The geometric-sum argument bounds the exponent below by a constant times N³ phi² for |phi|<=1/N and by a constant times N outside this band, uniformly. One may use the difference-phase identity from Hadamard's joint Fourier proof to get this bound on the consecutive block. Thus outside |phi|<=N^(-3/2)log N the integral is negligible at the local Gaussian scale. The sum of absolute third centered moments of the weighted geometric variables is O(tau^-4): for tau*k<=1 use the O((tau*k)^-3) bound for the geometric third moment, and otherwise the exponential tail. The tail modification preserves this bound. On the small box the centered quadratic approximation therefore has error O(sqrt(tau)*log³ N). Fourier inversion gives the equal local Gaussian constants (no other lattice arc). Since the targets differ from the respective means by o(tau^-3/2), their probability ratio tends to one.

Now multiply the product-normalizer ratio by the ratio of exact-mass local probabilities. The conditional probability-generating function E[y^B | S=r] tends to exp((y-1)exp(-x)). This holds for every fixed y>0, thus gives convergence of exponential moments and all polynomial moments; y=0 directly gives the atom at zero. The Gumbel statement is its zero-count specialization.

For the optional mark use the truncated product (y=0). The ratio of its coefficients at r-d-1 and r equals q^(d+1) times the ratio of the two truncated exact-mass probabilities; the latter tends to one by the same local limit. This proves the displayed finer mark law.

## Finite coefficient replay

For c=4,6 and r=500,1000,2000 choose d as the nearest integer to log(c/tau)/tau, so x is near zero and the limiting mean is near one. During the c colored partition convolutions, track the first and second raw moments of the count of parts above d. For an above-d weight k the in-place updates (in decreasing moment order) are

    H[n] += H[n-k]+2*M[n-k]+A[n-k];
    M[n] += M[n-k]+A[n-k];
    A[n] += A[n-k].

For a below-or-equal-d weight also convolve H and M by the ordinary partition recurrence; equivalently process all such smaller k first, when H=M=0. A separate truncated convolution supplies P_c^d. At r=2000,c=4,d=74, the exact count mean is .99542527, variance .88407650, and zero atom .34749951, versus limiting Poisson parameter 1.00030277. The ratio of marked/unmarked terms is .01544474 versus the leading .01354412. At c=6,d=63 the count mean is 1.02468289 versus parameter 1.02208794. These are finite illustrations; the fixed-mass generating-function argument proves convergence.

## Three archive draws

- [Labelled Pell wing coupon-collector clocks](https://github.com/eliottcassidy2000/math/commit/3c474d9a4ab2b551d05a458ac851dc750cafe05e): independent rare hit counts yield a Gumbel zero-missing event. Here the complete rare tail count survives the fixed total mass constraint, rather than only the zero-count event.
- [Pollock near-edge Pell logarithmic-square packing](https://github.com/eliottcassidy2000/math/commit/6bd7d9fc8b25a3905545dcae9b5841b731f40227): a logarithmic scale changes the accounting near a geometric edge. Here solving tau*d~log(c/tau) gives residual r of order d²/log² d, not the bulk d² scale; the Pell prime supply theorem is not needed.
- [One surviving Gilbreath middle-prime boundary layer](https://github.com/eliottcassidy2000/math/commit/84a7af156b66bd7f857290ddcb1c5812a93b8621): removing almost all packets can leave a special surviving phase's effect. Here keeping the optional physical mark yields a first-order rare probability invisible to its limiting zero frequency.

Scope: exact marked certificate banks and unrestricted colored separator partitions. Not an asymptotic for unmarked tournament classes or actual Pollock or prime-gap representations.
