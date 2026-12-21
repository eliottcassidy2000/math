# Leading small-intercept escape rate for the continuous Collatz comparison

For the continuous scalar survival rate R(b), the [stationary entrance candidate](riemann-collatz-small-wall-stationary-entrance-law.md) is indeed the leading term:
```
1 − R(b) = F(b)/2 + o(b)       (b ↓ 0),
```
where F is the stationary distribution function of the two-sided scalar affine chain with fair maps E(x)=x/2 and O(x)=(3x+1)/2. Since F(2^(−k)u)=2^(−k)F(u) for 1/4≤u<1/2, this gives the leading coefficient on every dyadic ray and uniformly in its phase. It does not assert that the dyadic profile is nonconstant. This sharpens the [linear-order estimate](https://github.com/eliottcassidy2000/math/blob/31f7a41ed0ca44ef67740b205a2d1bcb904431fc/research/euclid-collatz-small-intercept-linear-survival-loss.md). All results here are about the fair-bit continuous certificate, not integer Collatz orbits.

## Normalize at odd times

Start at height 1 immediately after an odd symbol; any two positive fixed starting heights above the wall give the same exponential rate by monotonicity and fixed increasing all-odd prefixes. From one odd time to the next, let e be the number of intervening even symbols, so its fair weight is 2^(−e−1). The landing map is T_e(x)=1/2+(3/2)2^(−e)x. A block is safe iff e<k_b(x):=ceil(log₂(x/b)). All odd-time states lie in [1/2,∞). For s near 1 multiply each block weight by s^(e+1). This gives the multiplier c_s=s/(2−s) times the geometric probability law (1−s/2)(s/2)^e. Its kill probability at state x is h_{b,s}(x)=(s/2)^k_b(x). Let μ be the stationary odd-time law at s=1, and Q_b=μ(h_{b,1}).

The stationary per-tick entrance rate for the full chain is Q_b/2: when the most recent odd symbol is e+1 ticks before the prospective entrance, its odd-time state has law μ, and the subsequent e+1 even symbols have probability 2^(−e−1). Including the probability 1/2 of that odd symbol gives 2^(−e−2). The entrance condition is exactly e=k_b(x)−1. Summing gives Q_b/2. By the one-step fair stationary recursion this rate is F(b)/2, so Q_b=F(b).

## Uniform escape estimate per block

Fix a small exponent a in (0,1) with E_{s=1}[(3·2^(−e)/2)^a]<1. Such an a exists because the derivative at a=0 is log(3/4)<0. In the distance cost |x−y|^a, same-e coupling contracts the un-killed tilted kernel by a uniform factor θ<1 for s near 1. For |s−1|≤Cb, the maximum of h_{b,s} is O(b) uniformly in x≥1/2 (use k_b(x)≥log₂(1/(2b))). Unconditional a-moments after a block are bounded by θ times the old a-moment plus 2^(−a); conditioning on safety divides this bound by at most 1−O(b). Thus the sequentially conditioned laws of all surviving block histories have bounded a-moments for each fixed initial height, uniformly in time and in small b.

The one-step difference, in transportation cost |x−y|^a, between the conditioned and unconditioned next laws is O(b): couple unchanged outcomes on survival, and replace the killed mass by an independent draw from the conditional law. Killed outcomes land at height at most 1/2+3b/2, and the replacement has the uniform moment bound. Switching the un-killed tilted kernel back to the fair kernel similarly costs O(|s−1|), using geometric total variation and T_e(x)≤1/2+3x/2. Consequently the conditioned law after j surviving blocks is within O(θ^j+b) of μ in transportation cost, by iterating the contraction. Existence of μ follows from the same contractive affine series; it has finite a-moment.

This closeness implies, uniformly for large j and small b with |s−1|≤Cb, that the next conditional death probability is Q_b+o(b). Here is why the step function causes no loss. The family h_{b,s}/b is uniformly bounded for x≥1/2. On every fixed compact interval it has a uniformly bounded number of discontinuities, at x=b2^k, and there h_{b,s}/h_{b,1}=1+O(b log(1/b)). At infinity both profiles are bounded by O(x^(−1/2)) for small b (the b^(−O(b)) factor is bounded). The invariant μ has no atoms: any atom of maximal mass at y>1/2 would require every inverse image T_e^(-1)(y) to be an atom of that same mass, impossible because all the preimages are distinct and all e have positive weight; at y=1/2 there is no preimage. Hence the μ-mass of a δ-neighborhood of any one jump tends to zero uniformly in the jump location. Couple and bound the probability of crossing a jump using this mass plus O((θ^j+b)/δ^a). First take large j, then small b and δ (for instance δ=b^(1/(2a)) after θ^j≤b). This proves the uniform o(b) error in the late-block hazard.

## Transfer back to single bits

Write s=1+O(b). The generating sum over j safe complete blocks has weight c_s^j times tilted survival probability for j blocks. By the late-block hazard estimate its per-block root is bracketed by c_s(1−Q_b±o(b)). The full per-bit survival generating function differs from the sum over all complete-block counts by a multiplicative factor between 1 and 1/(1−s/2), since a safe incomplete block consists of j trailing even symbols with total possible weighted sum bounded by Σ(s/2)^j. Thus the convergence radius is bracketed by the complete-block test. For any fixed ε>0 set s=1+Q_b/2±εb. Since c_s=1+2(s−1)+O(b²), the product bracket lies strictly below 1 at the lower choice and strictly above 1 at the upper choice when b is small. The radius is 1+Q_b/2+o(b). Its reciprocal, the exponential survival rate, is 1−F(b)/2+o(b), as claimed.

The critical order of limits matters here: a Poisson limit on bounded rescaled time intervals would not give this conclusion by itself. The conditioned block contraction supplies the uniform late-time comparison that is needed.

## The leading coefficient is genuinely nonconstant

Suppose F(u)/u were constant C on the fundamental dyadic band. Then the small-wall identity yields F(x)=Cx on (0,1/2), and applying it once to x/2 gives the same for all 0<x<1. Here C>0: F tends to one at infinity, and further even steps give positive probability at every positive height.

Stationarity gives F(y)=2F(y/2)−F((y−1)/3) for y>1, just by writing the original stationary formula at y/2. It now forces F to be affine on each unit interval: the two arguments stay in earlier unit intervals for all y in (n,n+1), n≥1. If g_n is the slope divided by C, then
```
g_0=1,
 g_n=g_floor(n/2)−g_floor((n−1)/3)/3.
```
But g_1=2/3, g_2=1/3, g_4=g_5=1/9, g_8=0, and g_16=−1/27. A distribution function cannot decrease on (16,17). Thus F(u)/u varies with dyadic phase. In particular (1−R(b))/b has no single limit as b decreases to zero, although its limit is explicitly F(u)/(2u) along every ray b=2^(−k)u.
