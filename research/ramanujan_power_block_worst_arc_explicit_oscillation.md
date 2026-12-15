# Closed worst-arc profile for one dyadic power block and local differences

The [rotating-arc L² profile](https://github.com/eliottcassidy2000/math/blob/962cd8a3b25f7894fb8b482c96d5ddf182307cdc/research/real-power-rotating-arc-leading-profile.md) keeps two endpoint phases using [Wang's second moment](https://arxiv.org/html/2612.20263v1#S1.SS1). For one dyadic block the same two endpoints give a *uniform* interval formula, with a closed worst-arc constant, even for 0<theta<1/2. This is not an extension of Wang's power-sum theorem for independent tuples.

Let D_N be the largest discrepancy in arc mass of the empirical measure of alpha n^theta modulo 1 for N<=n<2N. Put a=2^(1-theta), b=1, m=a-b and delta_N=distance(alpha[(2N)^theta-N^theta], Z) in [0,1/2]. Then
```
D_N = R(a,b,delta_N)/(2 alpha theta N^theta)
      + O(N^(-2theta)+N^(theta-1)),

R(a,b,d) = (m+2 b d)^2/(4m)   if d <= m/(2a),
           (a+b)d(1-d)         if d >= m/(2a).
```
Consequently the normalized values N^theta D_N have exactly the interval [(a-b)/(8 alpha theta), (a+b)/(8 alpha theta)] as their subsequential limits. There is no single leading constant. For the [local Pascal difference phase](https://github.com/eliottcassidy2000/math/blob/aa89ce1998f5bfe7aeadc8e75d5d882e8bcfcfbd/research/ramanujan_power_sum_local_pascal_discrepancy_crossover.md) in the growing-scale range, the same R applies with the two inverse endpoint slopes divided by N in place of a,b and with its own endpoint phase separation. The uniform error is O(L^(-2)+(1+L)/N) there. No all-prime inference follows.

## Why the bound is uniform and how the constant is found

With x uniform in [N,2N], the phase y=Phi(x) has monotone change of variables with density w(y)=1/(N|Phi'(x)|) on its support [u,v]. For any arc [s,t), the mean-zero periodic interval indicator has the zero-mean primitive
```
P(y) = (B2({y-t})-B2({y-s}))/2,
B2(z)=z^2-z+1/6.
```
This identity also holds for arcs wrapping through zero, by choosing a lifted endpoint t. Integrate once against w to get P(v)w(v)-P(u)w(u). The remaining integral against w' is O(L^(-2)) uniformly in s,t: use a bounded periodic primitive of P, then |w'|=O(L^(-2)) and total variation of w' of that order on the real phase support. For the dyadic power block L=N^theta. Sampling x at integers costs O((1+L)/N) uniformly since each wrapped phase arc has O(1+L) monotone preimage intervals, and counting each costs at most two. This argument sees the same endpoint primitive as the Fourier calculation, without needing a moment estimate for this one-input case.

The supremum over s,t of the endpoint difference is half the oscillation of two shifted B2 functions. Shift the larger coefficient to zero, and reflect if needed so the second is at d∈[0,1/2]. This leaves H(z)=a B2({z})-b B2({z-d}) with a>b>0, up to the common scale (and an irrelevant overall sign if the larger weight was at the other endpoint). On both smooth arcs H is convex with second derivative 2m. Its maximum is at 0 since H(0)-H(d)=(a+b)d(1-d)>=0. The arc (0,d) is decreasing. The minimum on the remaining arc occurs at d if 2ad>=m, and otherwise at 1/2-bd/m. Substitution gives the two displayed pieces of R. Numerically scanning 10,000 circle positions for each of 204 parameter choices matched the exact formula to within 3e−9.

Finally alpha(2^theta−1)N^theta grows without bound with increments tending to zero. Taking the first crossing of each integer plus any fixed phase shows that its residues approach every phase along a subsequence. Since R is continuous and increasing on [0,1/2], evaluation at the endpoints gives the displayed limit interval.
