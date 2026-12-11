# A theta correction at the totient discarded-tail alias boundary

Extend [the discarded-tail prefactor](https://github.com/eliottcassidy2000/math/commit/ba918f6c94ba55fea8fc1ebe1c8379fc57f86158). Let V=Y T_Y for the independent totient prime tail. Use the exact tilt s with K'(s)=H, and consider H/s²→κ∈(0,∞). The endpoint asymptotics give e^s~Hs log Y here. Under the tilted law write λ for the sum of occupation probabilities on Y<p≤2Y. Then, for fixed a≥0,

    Pr(V≥H+a/s) =
      (1+o(1)) exp(K(s)−sH−a)/(s sqrt(2πH)) · Θ_κ(λ),
    Θ_κ(x)=sum_(j integer) exp(−(j−x)²/(2κ)) / sqrt(2πκ).

In particular s(V−H) conditional on V≥H still tends to Exp(1); the prefactor retains the fractional phase of λ. This is an independent-model calculation, not a theorem about derivatives.

## Short-shelf coupling

Under the tilt the expectation of s times the budget beyond 2Y is smaller than every negative power of s: use the prime reciprocal-square estimate and the bound exp(s a_p)≤exp((1/2+o(1))s), where a_p=Y log[p/(p−1)]. Here log Y~e^s/(Hs). Markov permits discarding that budget with error smaller than any polynomial in s at any polynomial microscopic tolerance. On Y<p≤2Y, the maximal occupation probability is O(e^s/Y); Poissonization costs at most the sum of their squares, also negligible to every polynomial order. The count N is now Poisson(λ), λ~H. Given N, marks are iid with probabilities proportional to the tilted prime occupancies.

For the score J=s(1−a_p), replace the latter single-mark law by continuous density induced from weight exp(s a(x))/(x−1+exp(s a(x))) dx/log x, on [Y,2Y], with a(x)=Y log[x/(x−1)]. Partial summation with the classical PNT error gives a uniformly exponentially small CDF error in sqrt(log Y), times a polynomial in s. Quantile coupling on J≤C log s costs less than any polynomial tolerance; the discarded mass there is O(s^(−cC)), since the J densities are bounded by C' exp(−cJ). Taking C large and N=O(H) couples the sum with error smaller than s^(−m) for any prescribed m. The continuous J densities converge to e^(−y) on y≥0, with uniformly bounded variation and uniform exponential tails: apply the change of variable J=s(1−a(x)), whose derivative is comparable to s/Y throughout the shelf. Their means μ→1 and variances σ_J²→1. The mean identity at the exact saddle is sH=λ(s−μ)+o(s^(−m)) for every fixed m (the discarded budget and the density approximation both have that accuracy).

## Conditional local density and untilting

Given N=n, the microscopic budget is W=s(V−H)=ns−sH−sum_(i≤n) J_i. The usual Fourier density local limit holds uniformly on bounded standardized offsets, with normalization sqrt(n)σ_J. For completeness, bounded variation gives a uniform O(1/|ξ|) characteristic bound in the tails; convergence in L1 gives a strict modulus bound on compact frequency annuli, and the uniform exponential moments give the quadratic expansion at the origin. These three bounds prove the density local limit by inversion, and continue to give a uniform O(1/sqrt(n)) density upper bound after any sufficiently small real tilt of the J variables.

For n−λ bounded and W in a fixed compact interval the standardized jitter displacement tends to (n−λ)/sqrt(κ). The Poisson mass at n is (1+o(1))/sqrt(2πH). Thus the local W density there is, after summing the bounded values of n−λ, (1+o(1))/(2πH) times the corresponding Gaussian sum. The remaining values λ/2≤n≤2λ give an arbitrarily small relative error as the bounded n−λ window grows: exponential tilting the J density as above bounds its local value by O(1/sqrt(H)) times exp(−c min((n−λ)²,s|n−λ|)), uniformly on fixed W intervals. Outside [λ/2,2λ] the Poisson total mass is exponentially small. These bounds also give a uniform O(1/H) mass on all translated unit W intervals: in the same tilted density estimate use displacement from (n−λ)(s−μ)−w with w the translated interval center, so the exponentially decaying sum is uniform in w. The negligible shelf coupling preserves interval limits and this local bound by slightly enlarging the intervals.

Consequently integrating exp(−W) on W≥a contributes (1+o(1)) e^(−a)/(2πH) times the full Gaussian sum. The uniform local bound permits discarding the far positive W tail. Finally H/s²→κ rewrites the Gaussian sum as the displayed theta factor times the ordinary prefactor. The factor is bounded above and away from zero uniformly in the phase, so the relative error statement and the exponential-overshoot ratio apply without passing to a phase subsequence.
