# Odd and even first silent edits have independent Gumbel limits

The [first-silent-edit law](https://github.com/eliottcassidy2000/math/commit/101bd4817be38e2c49082039f525b8b3c53d0998) and the [even fixed-target Poisson edge](https://github.com/eliottcassidy2000/math/commit/2554fd3abb1a99b79e982b6e925e41b7593d5631) can be coupled. For a uniform labeled n-vertex tournament let M_2 be its first positive odd silent edit distance and M_3 its first positive even one. With probability tending to one the carriers are respectively a transposition and a three-cycle, and M_s is below its mean mu_s. Use
```
mu_2=n−1,        V_2=n−2,
mu_3=3(n−2)/2,   V_3=3(n−2)/4.
```
The two variables
```
[(mu_s−M_s)^2/V_s − 2s log n + log log n]/2
         + log(s! sqrt(4*pi*s)),       s=2,3
```
converge jointly to independent standard Gumbels. The upper transposition and three-cycle carrier extremes can both be included in this joint statement, independently in the limit. Those upper carrier extremes need not be the largest odd or even silent edits among all relabelings.

One pair's distance is 1+2 Bin(n−2,1/2); one triple support's distance is 2 Bin(n−2,3/4), independent of its internal comparisons as far as the distribution is concerned (its internal contribution is either zero or two and is one more Bernoulli 3/4). Write u_s=sqrt(2s log n−log log n+x_s). A binomial standardized tail at u_s is (1+o(1))exp(-u_s²/2)/(sqrt(2*pi)u_s), insensitive to any fixed internal shift. Multiply by C(n,s) to get expected tail hits e^(-x_s/2)/(s!sqrt(4*pi*s)). Larger supports miss the respective lower tails exponentially by the fixed negative tilt: their outside mean is support size divided by two, separated from the smallest parity-compatible mean. The full orbit bound deals uniformly with large supports.

## The mixed overlap is the crucial new check

At an outside vertex a transposition's edit count is twice its pair-XOR, and a triple's count is the sum of its three pair-XORs. The XORs on distinct pairs are uncorrelated. For intersecting but distinct candidates, the only nonzero correlations are
```
two triples sharing two vertices: rho=1/3,
a pair contained in a triple:     rho=1/sqrt(3).
```
All other correlations are zero. Across rows these are iid vectors; boundary edits inside the finite union have bounded effects. For disjoint fixed candidate tuples, the tails factor up to 1+o(1). To bound the error from overlap it suffices to take disjoint candidates plus one extra intersecting candidate, then retain only isolated hits as in the fixed-target proof. The extra candidate can have a nonzero covariance with at most one of the disjoint ones.

For a correlated pair with standardized thresholds a sqrt(log n), b sqrt(log n), the tilted Chernoff exponent for matching signs is (a²+b²−2rho ab)/(2(1−rho²)) times log n. Opposite signs only increase the exponent. The tilting coordinates are positive even for the unequal pair (a,b)=(2,sqrt(6)), since each exceeds rho times the other. Taylor error is o(1), and the log-log correction costs only n^o(1). For two triples with a=b=sqrt(6) this exponent is 9/2, beating their four distinct labels. For a pair contained in a triple it is 15/2−3sqrt(2)>3, beating their three distinct labels. All uncorrelated intersections lose at least one label with no rate discount. Thus each extra-intersection correction is o(1), including when the marked targets come from opposite tails or different parities.

The expected number of overlapping hits goes to zero by the two-candidate case. For the isolated process each fixed mixed factorial moment consists only of disjoint tuples; deleting tuples with an extra intersecting hit has vanishing cost by the same bound at that factorial order. Independent Poisson tail counts follow, and then take their zero events. A triple generates two inverse-cycle masks, but the minimum depends on whether its support hits, not on mask multiplicity.
