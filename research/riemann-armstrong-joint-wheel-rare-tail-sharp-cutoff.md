# Simultaneous rare Armstrong wheel reversals have one sharp cutoff

The [joint height-record cross-polytope](https://github.com/eliottcassidy2000/math/blob/bc1cf08258eef84c63faf8b44c26dad4270e5aaa/research/riemann-armstrong-joint-third-shift-record-cross-polytope.md) shows competition for prime collisions at neighboring shifts. In the limiting random Euler law the same competition gives an exact simultaneous tail, not just an order bound.

Fix distinct offsets g_i divisible by six and signs s_i in {+1,-1}, for i=1,...,k. Use one independent uniform residue J_p for each p>=5, **shared by the k offsets**, and define X_i=s_i[c_0+sum_p g_p(J_p+g_i)], with c_0=log(4/5) and g_p the local score from the [wheel law](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md). This is the joint limiting law when a common h divisible by six is sampled: finite-prime CRT works simultaneously, and for each coordinate the omitted large-prime score has vanishing mean absolute value by the same collision-residue estimate as in the one-dimensional law.

Put
```
m_p = max_j sum_i s_i g_p(j+g_i),
B(y) = c_0 sum_i s_i + sum_(5≤p≤y) m_p,
y(x) = inf{y : B(y)≥k x}.
```
Then as x→infinity,
```
-log P(X_i>x for every i) ~ y(x).
```
In particular log log[-log P]=k x−C_g,s+o(1), where C_g,s is the constant in B(y)=log log y+C_g,s+o(1). This is more stringent than a product of independent one-shift reversals: a single shared residue spends the prime on one coordinate only.

## Upper estimate via the sum

For sufficiently large p, the k positive collision residues at j=2s_i−g_i are distinct and disjoint from the k negative ones. At each positive collision the summed score is 1/p+O_g(p^-2). The negative collisions have leading term −1/p, and all other residues score O_g(p^-2). Hence m_p=1/p+O_g(p^-2); if several residues nearly maximize, their number is at most k.

The [one-coordinate cutoff tilt](https://github.com/eliottcassidy2000/abstract-structures/blob/e2aa30bc8a16ea05efc67ef529240ce97aa05833/abstract-concepts/armstrong-orientation-euler-law-sharp-deviation-tail.md#no-cheaper-way-to-reach-the-same-tail) works without requiring a unique maximizing collision. In the low range p≤(1−eta)y, the k favorable summands lie between one copy of the maximizing exponential and k copies; the extra log factor at each p is at most log k, totaling o(y). The nonpositive and noncollision terms remain exponentially smaller there. The narrow band costs O(eta y); in the upper range the estimate for rare collisions acquires just a fixed multiplicative factor O(k), and the very high range still uses E|local score|=O_g(p^-2). Thus at t=y log y, log E exp(t sum_i X_i)=t B(y)−theta(y)+o(y). The single event sum_i X_i>kx is necessary for the joint event, so exponential Markov gives the lower bound (1-o(1))y on its negative log probability.

## Lower estimate via balanced reassignment of the primes

Fix eta>0 and force one residue at every prime through Y=(1+eta)y. For p≤z=(log y)^2 take a residue maximizing the sum as above. The resulting partial score of each coordinate is O_g(log log z)=o(x). On z<p≤Y we can choose which coordinate gets the positive collision; its score differs from 1/p by O_g(p^-2), and all other coordinate scores are O_g(p^-2). All of these approximation errors altogether are O_g(1/z)=o(1/log y), uniformly over assignments.

The total weight of the assignable primes above z exceeds the sum of the deficits of the k coordinates by a positive constant depending on eta times 1/log y. Indeed B(Y)−B(y) is asymptotic to log(1+eta)/log y by the prime number theorem on this fixed-ratio interval. Subtract the preceding O(1/z) approximation, and reserve a small common margin for each coordinate. Allocate primes to each coordinate in turn until it reaches that target; a final weight overshoots by at most 1/z, so the sum of overshoots cannot exhaust the reserved surplus. Any extra primes can go to one coordinate. This leaves each score above x with margin of order 1/log y.

The forced assignment costs exp(-theta(Y)+O(1)). The remaining independent tail in each coordinate has mean absolute value O_g(1/Y), so with conditional probability tending to one all margins survive. The joint probability is therefore at least exp(-(1+eta+o(1))y). Let eta go to zero. This obtains the same sharp prime cutoff for all the requested reversals at once.

All probabilities here concern limiting local products, not the occurrence of actual prime triples.
