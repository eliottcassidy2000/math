# A lower bound for the first-prime mean and a one-sided test for RH

This takes the [pinned prime average](../grh_pinned_dyadic_prime_average_20261208/README.md) as the observable rather than discarding it. We get an unconditional limsup lower bound, a much stronger bound under RH, and a converse. The underlying sign inequality is not proved unconditionally. The section on primitive characters gives a separate paired sign test for Dirichlet GRH.

## 1. Ordinary RH is equivalent to eventual positivity of the first-prime read

Use exactly the original signed tournament window

    W(u)=(1-u/2)_+−2(1-u)_+,
    P(X)=sum_(p prime) (log p) W(p/X).

There are no higher prime powers in P. Define A(X)=sum_(p<=X) (X−p) log p. Then

    P(X)=[A(2X)−4A(X)]/(2X).

In particular RH holds if and only if A(2X)/(2X)^2 >= A(X)/X² for every sufficiently large **real X**. The eventual inequality on a single geometric progression alone is not asserted to imply RH.

### Why the lower bound is positive

Write S for the same read using Lambda instead of first primes. The prime number theorem and partial summation give

    (S(X)−P(X))/sqrt(X) -> M(1/2)/2,
    M(s)=(2^s−2)/(s(s+1)).

Only squares contribute at this order: their normalized limit is (1/2) integral W(u) u^(-1/2) du; higher powers are O(X^(1/3) log X) before normalization. So removing the prime squares adds a positive bias b=2(2−sqrt(2))/3=0.39052429... to P/sqrt(X). This step is unconditional.

The integrated explicit formula gives S(X)=−sum_rho M(rho)X^rho+O(log(2X)). Under RH,

    |S(X)|/sqrt(X) <= (2+sqrt(2)) C + o(1),
    C = sum_rho |rho|^(-2) = 2+gamma_E−log(4pi).

All sums here count multiplicities. The constant is obtained by evaluating xi'/xi at 1 and 0 in the Hadamard product: their difference is sum 1/[rho(1−rho)], and the functional equation gives the difference 2xi'/xi(1). The displayed value follows from the Laurent expansion of zeta and the digamma value at 1/2. See also [Bombieri–Lagarias on Li's criterion](https://websites.umich.edu/lagarias/doc/bombieri.pdf), where xi'/xi(1) is the first Li coefficient. The bound uses |rho+1|>=|rho| and |2^rho−2|<=2+sqrt(2).

Consequently RH implies, uniformly for all large X,

    0.2328169... − o(1) <= P(X)/sqrt(X) <= 0.5482317... + o(1).

The first-prime mean is strictly positive, not merely small. The same proof with weight (1-u)_+ gives the separate equivalent condition A(X)<=X²/2 eventually, and under RH the area deficit X²/2−A(X) is at least (2/3−C−o(1))X^(3/2)= (0.6204752...−o(1))X^(3/2).

### Why eventual positivity forces RH

The Mellin transform of P, for Re s>1, is M(s) times

    sum_p (log p)p^(−s) = −zeta'/zeta(s) − sum_(k>=2,p) (log p)p^(−ks).

The prime-power correction is holomorphic on Re s>1/2. The multiplier cancels the real pole at 1 and does not vanish at any nontrivial zero with Re s>1/2. No other real singularity lies in that half-plane: zeta has no real zero in (0,1), as follows from the alternating eta series. If P had either eventual sign, Landau's positivity principle would force the abscissa of convergence to be <=1/2, excluding all off-line poles to the right. The same argument applies to the area deficit after dividing by X: its transform is 1/[2(s−1)]−[sum_p (log p)p^(−s)]/[s(s+1)], again with the real pole canceled at 1.

For clarity, the version of Landau used here applies also to signed functions with one eventual sign: cut away the initial finite interval, take the nonnegative sign, and substitute t=log X. If the real abscissa were a point of holomorphic continuation, expand around a real point just to its right on a disk crossing the abscissa. Taylor coefficients in the direction of decreasing real s are nonnegative moments of the positive density; Tonelli then gives actual integral convergence to its left, a contradiction.

In fact, if RH is false, then for every 1/2<theta<sup_rho Re rho,

    limsup P(X)/X^theta = +infinity,
    liminf P(X)/X^theta = −infinity.

Apply the same argument to either K X^theta−P or K X^theta+P for any K>0, neither of which gains a real singularity to the right of theta. This gives an **unconditional** lower bound limsup P(X)/sqrt(X)>=b: if RH is false the limsup is infinite; on RH the log-Cesaro mean of S(X)/sqrt(X) is zero, by absolute summability and the absence of real ordinates, so the mean of P/sqrt(X) is b. This unconditional limsup is weaker than the all-large-X bound on RH.

## 2. General Dirichlet characters: retain two signs so a real zero cannot hide

For a primitive chi define F_chi(t)=e^(−t/2) Re sum_p (log p)chi(p)W(p/e^t), including the trivial character for q=1. Taking the real part averages chi and conjugate chi on real t. It does not cancel a nontrivial pole: at a shared zero the multiplicities add, and otherwise only one L-function contributes. Fix h>0. For each positive integer a use a Gaussian of standard deviation a, fixed as t tends to infinity, and define two real reads

    G_a(t)=1+(g_a*F_chi)(t),
    J_a(t)=(1+a)G_a(t)−aG_a(t+h).

Dirichlet GRH for chi is equivalent to both G_a and J_a being eventually nonnegative in t for every sufficiently large integer a (the thresholds can depend on chi and a).

On GRH all noncentral frequencies are damped by exp(−a² gamma²/2); their absolute coefficient sum after the second read is at most (1+2a) times that damped sum, which tends to zero as a->infinity by the positive gap from gamma=0 for this fixed character. The constant left in both reads is 1−M(1/2)[m_chi(1/2)+1_{chi²=1}/2], positive. The two pieces are the central zero multiplicity and the first-prime square correction, whose fixed-character asymptotic follows by PNT in progressions. Thus both reads are eventually positive for large a.

Conversely, fixed Gaussian convolution multiplies each right-half-plane pole, in the normalized Laplace variable lambda=s−1/2, by exp(a² lambda²/2). The correction from the negative-time tail is entire because the original prime stream is zero there and the smoothed tail decays Gaussian-fast. For the finite forward difference in J_a the multiplier is 1+a−a exp(h lambda), up to an entire initial-interval correction. The added 1 only contributes at lambda=0.

* If there are off-line poles but no real positive pole, the first read cannot have eventual nonnegative sign by Landau.
* If there is a real positive pole, take the rightmost such pole lambda_*. Its residue before the second read is positive because −M(1/2+lambda_*)>0. The difference multiplier is negative there for all sufficiently large a. It thus gives J_a a negative residue at lambda_*. If J_a were eventually nonnegative, its real abscissa would have to equal lambda_* (all larger real points are regular, and the pole prevents a smaller abscissa), but a negative residue there is impossible for a nonnegative Laplace tail.

This sign-reversal guard is needed: a real exceptional zero could push the first read up, not down. The two-read result trades a symmetric cancellation bound for two explicitly oriented lower-bound inequalities; it does not establish either one unconditionally for all heights.

## 3. What a finite zero verification already buys

For zeta, use a fixed log-Gaussian width sigma>0 on P(e^t)e^(−t/2). If all zeros up to height T are verified critical, their absolute contribution is at most (2+sqrt(2)) C. Indeed even without RH every summand in Re sum 1/[rho(1−rho)] is positive, so the verified part can be bounded by the full C. The remaining zeros contribute at most

    O( e^(t/2+sigma²/8−sigma²T²/2) log(2T)/T ),

using the Gaussian multiplier and the usual zero count. Thus the smoothed positive lower bound holds on a finite range extending to t<=sigma² T² (where the tail tends to zero as T grows), once t is large enough for the prime-square asymptotic and the smoothing error to be small. This is a finite-height consequence only; it does not let us pass beyond T without new information. It is compatible with the earlier prime-only deterministic schedule and shows where a lower-bound attack can use finite verified data, rather than simply assuming the full hypothesis.
