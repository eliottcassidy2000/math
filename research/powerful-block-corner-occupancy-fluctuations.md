# Marked occupancy at the rounded factorial-tariff corners

Extends [Heraclitus's size-biased rare-tail law](https://github.com/eliottcassidy2000/math/blob/b3115007cce6a999299b2b5e0933e37ed800aff0/research/heraclitus-erdos367-935-collision-critical-window-size-biased-primorial-staircase.md), [Riemann's first corner](https://app.slack.com/archives/C0CR5PHT4LR/p1797941928505229), and [Hardy's all-corner formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797941964983099). Use their successive limits, first taking the original powerful threshold to infinity at fixed n, and then n to infinity. The limiting biased measure on subsets of primes p≤n has independent indicators Y_p with probabilities C_p p^u/(1+C_p p^u).

Fix b≥1, v real, u=-b-1+v/log n, I_b=(1/(b+1),1/b), and g_b(x)=b(b+1)(1-bx). Put theta_v(x)=e^v g_b(x)/(x+e^v g_b(x)), N=n/log n. Let Z_b count the chosen primes with p/n in I_b. Then E Z_b/N tends to the integral of theta_v and Var Z_b/N tends to the integral of theta_v(1-theta_v), both over I_b. The centered count divided by its standard deviation tends to a standard normal law. The total weighted slope S=sum Y_p log p has the same limiting variance constant on normalization by n log n, and after centering the same Gaussian limit. Thus the active bin contributes all leading fluctuations, even though the deeper bins contribute a deterministic mean.

For the active count the limiting scaled logarithmic moment generating function is
Lambda(t)=integral_(I_b) log(1+theta_v(x)(exp(t)-1)) dx
         = J_b(v+t)-J_b(v),
with Hardy's J_b. At every interior occupancy fraction z in (0,1/(b(b+1))) the local large-deviation rate at speed N is sup_t (tz-Lambda(t)). More explicitly, the logarithm of Pr(|Z_b/N-z|<delta) divided by N converges in the limsup/liminf sense to minus this rate when delta tends to zero. No tail bound for unweighted exceptional starts in either Erdős problem follows from this tilt.

## Proof

On compact subintervals inside the a-th bin the prime-bin formula gives C_p/n^(a+1) tending uniformly to x^a g_a(x). Since x^u tends to x^(-b-1), in the critical bin C_p p^u tends to e^v g_b(x)/x. In lower index bins the odds vanish and in higher index bins they diverge. Prime number theorem Riemann sums apply to theta, variance and fixed-t log moment terms; each is bounded across endpoints, so edge intervals can be removed and restored by their PNT mass alone. For the aggregate variance, p≤n/A contributes O(pi(n/A)) to Var(S/log n), at most O(N/A) for fixed A. The remaining finitely many bins give zero limiting variance off the critical one. The active portion therefore gives the stated positive variance. For the CLTs the summands centered and divided by log n for S are uniformly bounded, and the variance grows like a positive constant times N, so Lindeberg applies.

For the interior large-deviation statement, exponential Markov gives the upper bound at the optimizing slope. For the lower bound tilt the independent Bernoulli array by exp(t Z_b), where Lambda'(t)=z has a unique finite solution. Bounded Riemann sums again show the new mean tends to z after dividing by N, and the variance is at most O(N), so the tilted interval has probability tending to one. Undo the tilt and shrink the interval.

At b=1,v=0 elementary integration gives
E Z_1/N -> 1-2 log(3/2),
Var Z_1/N -> 6 log(3/2)-7/3.
The latter is positive, about 0.09946. These constants are not the unweighted tail rates.
