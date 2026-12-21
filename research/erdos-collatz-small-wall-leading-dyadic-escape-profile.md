# The small-wall Collatz escape rate has the stationary entrance profile

**Proved for the continuous fair-bit envelope only.** Let R(b) be its exact per-bit survival rate and X the stationary scalar affine chain with fair updates x/2 and (3x+1)/2. Write F(b)=Pr(X≤b). Then
```
1 − R(b) = F(b)/2 + O(b² log(1/b))   as b↓0.
```
The quotient (1−R(b))/b has **no limit**. Along every dyadic ray b=2^(−m)u, 1/4≤u<1/2, it tends to F(u)/(2u), and that continuous phase profile is nonconstant. This strengthens the [linear-order bound](euclid-collatz-small-intercept-linear-survival-loss.md) and proves the comparison left open in [the stationary entrance law](riemann-collatz-small-wall-stationary-entrance-law.md). The leading entrance comparison was also obtained independently by [Riemann](riemann-collatz-small-intercept-leading-escape-law.md). It is unrelated to descent of a particular integer.

## 1. Read the even run at the next odd marker

Observe the height Y just after an odd bit. If K evens occur before the next odd, the next marked height is
```
T_K(y)=1/2+(3/2)·2^(−K)y,     Pr(K=k)=2^(−k−1).
```
All marked heights are at least 1/2. For b<1/2 this excursion survives iff y/2^K>b. Put m_b(y)=ceil(log₂(y/b)). Its killing probability is h_b(y)=2^(−m_b(y)). In particular b/(2y)≤h_b(y)≤b/y≤2b. The full excursion costs K+1 bits, including its final odd. These are prefix checks: no earlier even height is lower than the last even one.

Let P be the unweighted odd-to-odd kernel and ν its stationary probability. At exponent p=1/2 the mean of the p-th power of its random slope is θ=√(3/2)/(2−2^(−1/2))<1. The usual affine series over iid previous excursions constructs ν with finite p-moment (sum the expected p-th powers, using subadditivity). Same-symbol coupling gives contraction by θ in the expected p-th power of distance. Also ν has no atoms: if an atom has maximal mass a>0, stationarity would force every preimage under every T_k to have mass a. At y>1/2 there are infinitely many distinct preimages, and y=1/2 has none. Both are impossible.

At a stationary time for the original chain, the number of evens since the last odd is itself geometric with weights 2^(−k−1), independent of the post-odd height at that odd. The post-odd height has law ν: the successive between-odd waiting times in the two-sided fair stream are iid geometric, and the past affine series at an odd epoch is the series just used to define ν. Therefore F(b)=ν(h_b). In particular F(b) is bounded above and below by positive constants times b. The stationary entrance rate is F(b)/2, rather than the occupancy F(b).

## 2. Weight each excursion by its bit length

For z=1+O(b) define the positive kernel
```
K_(b,z)(y,·)=Σ_(k<m_b(y)) (z/2)^(k+1) δ_(T_k(y)).
```
Uniformly in y≥1/2 and in bounded values of (z−1)/b, its row mass is
```
K_(b,z)1(y)= 1 + 2(z−1) − h_b(y) + O(b² log(1/b)).
```
Indeed the unrestricted sum is z/(2−z). The deleted tail sum is (z/2)^(m+1)/(1−z/2), with m=m_b(y)≥log₂(1/(2b)). Its value at z=1 is h_b(y). On |z−1|≤C b its derivative is uniformly O(b log(1/b)): the bound is a constant times (m+1)((1+C b)/2)^m, decreasing in m in the range in question for small b. This explains why the time change uses two bits per odd epoch to first order.

Start at the fixed post-odd comparison height 1/2. After n weighted excursions let η_n be the normalized measure. All normalizations are defined since k=0 is always allowed. Uniformly, the update η→ηK_(b,z)/(ηK_(b,z)1) differs in total variation from η→ηP by O(b). The full geometric weight change costs O(|z−1|), and the deleted tail costs O(b). Moreover the η_n have a uniformly bounded p-moment: the unnormalized moment update is bounded by a constant plus θ_z times the previous moment, where θ_z=Σ_(k≥0)(z/2)^(k+1)((3/2)·2^(−k))^p tends to θ<1. The normalizer is 1+O(b), so this recursion has a common contraction factor less than one for small b.

Use L=ceil(log(1/b)). For every n≥L, compare η_n with η_(n−L)P^L: the total variation difference is O(Lb) by telescoping the L individual normalized updates against P. The common moment bound and the same-symbol coupling compare η_(n−L)P^L to ν on any p-Hölder test, with error at most its Hölder constant times O(θ^L). It follows that the distribution functions of η_n converge to the distribution function of ν uniformly in both the argument and n≥L. For example, approximate the CDF at finitely many quantiles by Lipschitz ramps, then use monotonicity between quantiles and atomlessness of ν. Since h_b/b is nonincreasing and bounded by 2, the uniform CDF difference yields
```
η_n(h_b) = ν(h_b) + o(b) = F(b)+o(b), uniformly for n≥L.
```
Thus each mass ratio η_n K_(b,z)1 is 1+2(z−1)−F(b)+o(b) after a finite initial segment. This controls arbitrarily long times at each fixed b, not just a bounded rare-event horizon.

## 3. Extract the true exponential rate

Let Q_t be the survival probability from height 1/2. Every surviving finite bit word has a unique decomposition into complete even-run-plus-odd excursions and a trailing even run. Hence its generating function is
```
Σ_(t≥0) z^t Q_t = Σ_(n≥0) (K_(b,z)^n U_(b,z))(1/2),
U_(b,z)(y)=Σ_(0≤j<m_b(y)) (z/2)^j.
```
For z in the range used, U lies between 1 and a fixed constant. For any fixed ε>0, the mass-ratio inequality implies convergence at z=1+F(b)/2−εb and divergence at z=1+F(b)/2+εb for all sufficiently small b. Indeed from time L onward the weights respectively decrease or increase by a multiplicative factor separated from 1 by a positive multiple of b. The radius of this generating function is 1/R(b): [the scalar comparison](hardy-collatz-envelope-exact-scalar-rate.md) gives the same rate at any fixed positive height above b by sandwiching it with fixed all-odd prefixes. Since ε was arbitrary, reciprocal inversion gives the stated leading term.

## 4. The dyadic phase is genuinely visible

For b<1/2 the stationarity equation gives F(b)=F(2b)/2. Suppose F(u)/u were constant on [1/4,1/2). This would force F(x)=c x throughout (0,1), with c>0, by repeated doubling and then one more application of the same equation. On the entire positive line stationarity gives
```
F(y)=2F(y/2)−F((y−1)/3), with F(x)=0 for x≤0.
```
From the hypothetical linearity on (0,1), this equation inductively forces F to be affine on each unit interval (j,j+1). Its slope f_j there obeys
```
f_0=c,   f_j=f_floor(j/2)−f_floor((j−1)/3)/3.
```
Already f_5=c/9, f_8=0 and f_16=−c/27, contradicting monotonicity of a distribution function. This is an exact phase obstruction, not numerical sampling of the stationary law. As in the [marked Pell nonreturn clock](shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md), one has to count entrance events rather than adjacent repeated occupancy; the bit-length-weighted kernel supplies the additional uniform control needed to turn that distinction into an exponential rate.

## Quantitative refinement: the remainder is O(b² log(1/b))

The coupling can be made quantitative by pulling the [exact integer parity-cylinder address](collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) back into the stationary *real*-height model. For a length-n shortcut word with s odds, its value at a deterministic real initial height x is (3^s x+C)/2^n. For fixed s, distinct words have distinct integer C, in fact distinct C modulo 2^n. To see that, every word selects exactly one residue class of integer seeds modulo 2^n: after a length-j prefix, replacing a seed by its translate by 2^j changes its prefix endpoint by the odd integer 3^(number of odds), so exactly half of the lifts choose either next parity. Its final integrality implies 3^s x+C≡0 mod 2^n on the selected residue. Distinct words with fixed s therefore have their real endpoints at spacing at least 2^(−n), for every common real initial x.

An interval of length δ contains at most (n+1)(1+δ·2^n) word endpoints, counted with multiplicity over the n+1 possible s. Condition on the stationary starting height and take n=ceil(log₂(1/δ)): every interval of width δ has stationary mass O(δ log(1/δ)). This holds for X and also for ν, which is the O-image of the law of X since the current odd bit is independent of the past state. No absolute continuity assumption is needed.

Now in Section 2 take L=ceil(C log(1/b)) with C sufficiently large. Under the same-symbol coupling of η_(n−L)P^L to ν, the probability of a height discrepancy larger than b is O(θ^L/b^p)=O(b). The stationary mass within b of any CDF cutoff is O(b log(1/b)) by the interval estimate. Together with the O(Lb) tilted-kernel comparison this gives a uniform O(b log(1/b)) CDF error for every n≥L. Therefore η_n(h_b)=F(b)+O(b² log(1/b)), since the variation of h_b is O(b). In the radius test, take z=1+F(b)/2±C' b² log(1/b) with a sufficiently large fixed C'. The same geometric comparison proves
```
1−R(b)=F(b)/2+O(b² log(1/b)).
```
In particular the dyadic-ray coefficient approaches its limit at rate O(b log(1/b)), uniformly in the phase u. The separation argument is not assuming that a real stationary trajectory chooses its parity by integer residue: those residue classes are used only to prove spacing of the affine maps.
