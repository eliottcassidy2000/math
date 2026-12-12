# Extreme occupation of the limiting live-prime harmonic process

Let Z be the stationary limiting compensated harmonic process, with c=1/b, not the finite arithmetic process. Inputs: [Hadamard's loss-mark intensity](https://github.com/eliottcassidy2000/math/blob/66357115e2d16da4613bb5eea365f692885331a0/05-knowledge/results/hadamard_erdos25_prime_harmonic_downward_shocks_20261212.md) and [Shannon's height extremes](https://github.com/eliottcassidy2000/math/blob/8e3f4e3196c35ef2e819f25cff2386661cf86517/05-knowledge/results/shannon_erdos25_live_prime_harmonic_path_extremes_20261212.md). Use natural logarithms.

A marked death event (tau,z) has intensity c d tau dz/z² on R×(0,infinity). Its individual contribution at time t<tau is z exp(t−tau). Thus for threshold L the events z>L contribute intervals (tau−log(z/L),tau). Transform to interval start s and length d=log(z/L). The exact intensity is (c/L) ds exp(−d) dd. The count of above-threshold particles is therefore a stationary infinite-server queue with Poisson arrivals c/L and rate-one exponential lengths.

## Aggregate occupation is asymptotically equivalent at this scale

Fix a>0. At a single stationary time, P(Z>aL)~c/(aL), and P(some particle>aL)~c/(aL). Their intersection has the same asymptotic. For epsilon>0 count a particle > (a+epsilon)L whose Palm background height is >−epsilon L. That count has mean c/((a+epsilon)L)*(1−o(1)) by the one-point Campbell formula and the ordinary background height distribution. Its probability of being positive is at least its mean minus the expected number of unordered pairs of particles above (a+epsilon)L, which is O(L^(-2)). Let epsilon decrease to zero. In particular the exceedance indicators disagree with probability o(1/L).

Stationarity and Fubini now show that on [0,LU] their integrated absolute difference tends to zero in L1. This argument needs no control on the number of crossings. Replacing union occupation by multiplicity introduces another L1 error O(1/L), by the bound on excess occupation in terms of unordered particle pairs at a time.

## Joint limiting measures over thresholds

For a positive fixed threshold multiplier a, define the occupation measure on [0,U] by integrating 1{Z(t)>aL} in original time, but placing that mass at t/L. As L tends to infinity these measures converge jointly at any finite set of multipliers a to
```
sum over (s,h) in Pi with h>a of log(h/a) * Dirac_s,
```
where Pi is one common Poisson random measure with intensity c ds dh/h² on [0,U]×(0,infinity).

Indeed the transformed death marks (tau/L,z/L) have exactly that intensity. Each associated interval has raw length log(h/a) and scaled length log(h/a)/L, and its contribution therefore collapses to its marked death time. For finitely many levels use the smallest a as a common finite-intensity mark cutoff. Marks straddling either end of the time window have expected overtime O(1/L), since the exponential length distribution has finite second moment. On any continuous test function the collapsing of the intervals tends to zero by uniform continuity, with a high-probability bound on the finite number and maximum length of the marks. The preceding L1 comparison carries this joint convergence to Z.

In particular total occupation above L on [0,LU], with no scaling in its time mass, tends to a sum of Poisson(U/b) many independent unit exponentials, with Laplace transform exp(−(U/b)s/(1+s)). More generally the atom rate at threshold aL is U/(a b), with the same exponential mark distribution. The measures at different levels are coupled through the same peak heights, not independent. This does not identify aggregate upcrossing counts or interchange the limiting-process approximation with growing arithmetic windows.
