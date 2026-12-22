# Fixed-mass robust Jordan banks: the conditional length Gaussian

Extend [Hadamard's fixed-mass coefficient equivalent](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md) and [Euler's synchronized Boltzmann Gaussian](https://github.com/eliottcassidy2000/math/blob/3f9fbb1d2628628b3222dc8221bd9719ab70e590/research/euler-jordan-robust-bank-equal-length-boltzmann-law.md). The Gaussian width at **fixed mass** is strictly less than the one at fixed Boltzmann temperature.

Let c=b+1>=4 be fixed and take a uniformly random marked (partition, optimal b-fold bank) of total dimension n from the exact colored generating series

    Z_c(q)=sum_d (1+q^(d+1))*q^(c*d(d+1)/2)/(q;q)_d^c.

Write d for its certificate length register and I for the optional mark. Set

    epsilon = pi*sqrt(c/(12n)),
    mu = log(2)/epsilon,
    beta = 1/2 - 6*(log(2))^2/pi^2 = 0.2079195916716755... .

Then (d-mu)*sqrt(c*epsilon/beta) converges to a standard Gaussian. Independently, I converges to a Bernoulli(1/3). More precisely, for d-mu=x*epsilon^(-1/2) with x in any fixed compact interval,

    Pr(d,I=i | mass=n)
       ~ w_i * sqrt(c*epsilon/(2*pi*beta))
             * exp(-c*x^2/(2*beta)),
    w_0=2/3, w_1=1/3.

The Boltzmann width was 1/(2c*epsilon); fixed mass leaves beta/(c*epsilon), i.e. approximately **41.584%** of the variance. This describes the bank-weighted ensemble, not the distribution of uniform unmarked partitions or adaptive decision-tree depth.

## Joint local limit

Use the strict-partition Bernoulli model from the cited proofs: for each color j and physical index k>=1, independently include k with probability p_k=(1+exp(epsilon*k))^(-1), with length L_j and total mass S. The unmarked ensemble conditions on S=n and all lengths equal. The marked ensemble shifts physical sizes in color c by one, loses that color's first factor (1+q), and includes the external mass 1; its exact relative normalization q/(1+q) tends to 1/2.

For one color the limiting covariance constants, after scaling length by sqrt(epsilon) and mass by epsilon^(3/2), are

    Var(length) -> 1/2,
    Cov(length,mass) -> log(2),
    Var(mass) -> pi²/6.

The middle identity is integral_0^infty x*exp(x)/(1+exp(x))² dx=log(2), by integration by parts. For the entire array the c length coordinates are independent before conditioning, with covariance I_c/2; their cross-covariance with total mass is log(2)*1, and the total mass variance is c*pi²/6. The exact means are ln(2)/epsilon+O(1) for each length and c*pi²/(12epsilon²)+O(epsilon^-1) for S. Shifting one color only changes subleading terms.

The full (S,L_1,...,L_c) local limit follows by the same Fourier estimate as Hadamard's mass/difference theorem, now allowing independent Fourier phases theta_j for *all* c lengths. Each factor phase is theta_j+k*phi; the shifted color uses k+1. The geometric sum bound suppresses |phi|>N^(-3/2)log N for N=floor(1/epsilon), uniformly in theta. Once phi is restricted, any |theta_j|>N^(-1/2)log² N is exponentially suppressed by the N low-index Bernoulli factors. The small box admits the centered quadratic expansion with error O(N^(-1/2)log^6 N), after discarding the superpolynomial tail k>N log² N, as in the cited proof. Gaussian domination then gives local probabilities uniformly on every compact box of scaled deviations. This argument has no other contributing lattice arc.

After conditioning the Gaussian on the mass coordinate, the length covariance is

    Sigma_L|S = I_c/2 - (6 log²2)/(c*pi²) * J_c.

Its restriction to the c-1-dimensional difference subspace is still 1/2 times the identity. The common direction has eigenvalue beta. Conditioning on equal lengths therefore leaves only that common direction; the variance of the common scalar is beta/c. Dividing the joint local probability on (n,d,...,d) by the previously proved mass/difference local probability gives precisely the displayed one-dimensional local Gaussian factor. The marked and unmarked arrays have the same limits, and their relative normalization is 1/2, so the optional mark is asymptotically independent. Summing the local limit across any compact scaled interval gives its Gaussian mass; then let the interval grow to obtain tightness and the weak limit. Positivity of beta follows also from strict Cauchy-Schwarz for the Bernoulli integrals.

## Moments, not just weak convergence

Tilt the physical Bernoulli parameters in every color by eta/c, with eta=lambda*sqrt(c*epsilon/beta) for any fixed real lambda. On the synchronization event this weights each realization by exp(eta*d). The change of the log product normalization is

    eta*mu + eta²/(4c*epsilon) + o(1).

The new mass mean differs from the old by eta*log(2)/epsilon²+o(epsilon^-3/2); the mean differences of lengths are still O(1), and the rescaled covariances are unchanged. Hadamard's mass/difference local limit applies uniformly to this modest tilt by the identical minor-arc bound (the first N Bernoulli variances remain bounded away from zero). Its new target mass probability divided by the old one tends, with the exact eta scaling, to

    exp(-eta²*6 log²2/(2c*pi²*epsilon)).

Multiplying the two normalization factors and centering by exp(-eta*mu) yields exp(lambda²/2). The same proof holds for the marked weight after its one-color size shift. Hence the centered standardized length has convergent exponential moments in a neighborhood of zero, and in particular Var(d)~beta/(c*epsilon), with the stated center valid to o(epsilon^-1/2). No constant-order centering correction is claimed.

## Finite exact illustration

For c=4,5,6,8 and n=500,1000,2000,4000 compute each d's two coefficients by c repeated bounded-part convolutions of (q;q)_d^(-c), and then its first two moments. Results at n=4000:

| c | c*epsilon*Var(d) | mark fraction |
|---:|---:|---:|
| 4 | .2060969003 | .3302014497 |
| 5 | .2061266769 | .3298363535 |
| 6 | .2061345671 | .3295072084 |
| 8 | .2060995610 | .3289246371 |

These converge to beta and 1/3 respectively. All coefficient counts are exact integers; ratios are rounded only for display.

## Three archive draws

- [Stable Schur strip sign routing](https://github.com/eliottcassidy2000/math/commit/9b78ef87b19b7697ecdb2630409b7aeb5a59497a): three adjacent levels can glue only while preserving their shared CRT phase. The present colors are independent before synchronization; the common length is a physical register that must be retained rather than integrated separately.
- [Gaussian Dickman time-arrow centered clock norm](https://github.com/eliottcassidy2000/math/commit/502d516890a3360e135d84b750f3fe3d428ec2e4): the bisector/separation split eliminates a common nuisance direction and leaves a quantitative Gaussian norm. Here mass projection removes precisely the rank-one covariance term from the common length direction, while orthogonal differences retain their variance.
- [Nested Gilbreath erasure checksum conditional entropy](https://github.com/eliottcassidy2000/math/commit/a4c82c975365d602feeff0de5b3a7bf977dd78fe): convergence of a grouped label law alone does not license conditional entropy; the proof controls the tails of the actual residual. Here weak Gaussian convergence alone does not license variance convergence, so the additional tilted local-limit calculation supplies the exponential moments.

The law is for exact marked fixed-mass colored banks. No conclusion about unrestricted tournament counts or the open arithmetic conjectures follows.
