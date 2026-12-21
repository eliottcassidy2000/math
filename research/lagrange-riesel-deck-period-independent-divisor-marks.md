# Independent divisor marks generate every mixed-clock lift-period law

[Euclid's positive quadrant dependence](https://github.com/eliottcassidy2000/math/blob/925ef90dbb8d61d40991efe5cb6aa4dd271904b9/research/euclid-riesel-deck-lift-period-deficit-association.md) and [Cauchy's seam census](https://github.com/eliottcassidy2000/math/blob/f77ec3d6bdd1a237da70628274bce27f86ffb4d9/research/cauchy-riesel-deck-seam-all-lift-period-counts.md) imply more than a pairwise inequality. The entire random period is an lcm of independent Bernoulli divisor marks, plus the minimum period dictated by the seam.

For odd d, write n for the order of the seam and r=n/rad(n). For p^a||d and m=d/p^a, assign to each divisor u|d the nonnegative integer
```
w_p(u) = φ(u) # {0≤j<a : u divides m p^j}
         − 1{u=p^j for some 0≤j<a}.
```
The subtracted term cannot make the weight negative, since when it is present at least one layer contains u. Independently for each u>1, omit u with probability
```
q_u = prod_(p^a||d) p^(−2 w_p(u)).
```
If Z is the lcm of the included u (empty lcm: 1), then **the uniformly sampled lift period in the named seam fiber has law lcm(r,Z)**.

To see it, expand gcd(k,N)=Σ_{u|k,u|N}φ(u) and H_p(k)=Σ_{j=0}^{a−1}1_{p^j|k} in Cauchy's count. This gives C_p(k)−H_p(k)=Σ_{u|k} w_p(u). After normalizing by the unrestricted fiber size, the probability at an admissible stride k is exactly product of q_u over u not dividing k. That is the probability of excluding all Bernoulli marks incompatible with k, and the CDF is zero on inadmissible strides. The divisor CDF determines the law by inversion. This is a representation of the period law, not a claim that each independent mark is a canonical subgroup of the lattice.

## Consequences beyond pairwise tails

All nondecreasing observables of the prime-valuation vector are positively associated. Indeed they are increasing functions of independent bits via the lcm map, and the elementary Harris inequality follows by conditioning on the last bit and inducting, using the product of the two conditional-mean increments for the last covariance. The same statement holds for two nonincreasing observables by negating both. The coupling with shared bits works simultaneously for all seams: higher required minimum periods (in divisibility order) can only increase the realized periods. There is even a direct coupling of actual lifts. Choose a minimal-period lift x₀ of z and translate a uniform zero-seam lift X by x₀. The result has period dividing lcm(period(X),r). Conversely period(X) divides lcm(period(X+x₀),r), and r divides period(X+x₀), giving equality.

At squarefree d=105 the three common marks linking pairs of full-rung failures are u=15,21,35, with omission probabilities 7^(−16), 5^(−24), 3^(−48). There is no mark for 105 itself. In general a mark can cover any proper subset of the top prime rungs, but not all of them: to cover a subset choose its full prime-power product and obtain positive weight from a prime outside the subset; for the full set every prime loses its own top rung in its own block. Thus the interaction mechanism consists of shared omissions, not a common mark that switches off the whole clock. This formalizes the two-prime independence boundary and explains the 7^16 multiplier. It is a model of the full finite deck-character gluing quotient, not a Riesel covering.
