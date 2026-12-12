# Annealed sampling cost in a reachable coupled-win window

The [smallest-box calculation](https://github.com/eliottcassidy2000/math/commit/0a617080c5db0bb5d66cd9ee1404871508108d4e) gives the full typical repair scale and exact suffix counts. The average cost of probing over random cutoffs is larger: exponentially growing in the total number of digits, rather than in its square root. This result concerns four signed orbits and one fixed qualifying prime p.

Put h=(p−1)/4, Q=h+1, c=log(p/Q). Let l_* be the least aligned suffix length admitting a strict coupled win and C_* the number of wins in that box at a uniform n-digit cutoff. Repeated uniform probing with replacement has conditional mean M_n=p^l_*/C_*. Define lambda(theta) as the Perron root of the three-state tilted transition
```
P diag(exp(theta), exp(−theta),1),
P = rho I + (1−rho) 1(pi_stationary)^t,
rho=1/p,  pi_stationary=(1/4,1/4,1/2).
```
Then
```
lim_(n→∞) (1/n) log E[M_n] = F_p,
F_p = log lambda(c−F_p).
```
The equation has a unique solution in (0,c): log lambda(theta) is strictly increasing for theta>0, starts at zero, and is positive at c. At p=73 the rate is about 0.27930787996, so in terms of X=73^n the mean cost is X^(0.0650997600+o(1)). This does not turn the determination of a winning suffix into a hard search; it quantifies a particular uninformed probing rule.

**Proof.** The exact box counts give, uniformly when l_*≥3, M_n between (p/Q)^l_* divided by a constant times (l_*+1), and a constant times (p/Q)^l_*. The few exceptional sizes l_*≤2 have bounded cost. Thus they have the same exponential mean rate as exp(c l_*). For l≥2 the tail event l_*>l is exactly |S_(n−l)|>l for the scored prefix walk. Set Lambda=log lambda, with associated good convex rate function I. The finite-state pressure gives the exact tail exponent at l/n→alpha in (0,1/2):
```
(1/n) log Pr(l_*>l) → −(1−alpha) I(alpha/(1−alpha)).
```
For completeness, Perron eigenvectors of the tilted positive matrix give a Markov change of measure with endpoint factors bounded above and below. Its mean is Lambda'(theta), and its law of large numbers proves the tail lower exponent by tilting to any interior target just beyond the threshold. The matching upper exponent is the exponential Markov bound. This also gives the upper bound on compact grids up to endpoints by continuity and monotonicity in l. Summation by parts over l, or the finite Laplace bound on such grids, yields the maximum of
```
(c a−I(a))/(1+a),   0<=a<=1,
```
where a=alpha/(1−alpha). If F is that maximum, the statement that its upper bound is attained is equivalent to sup_a[(c−F)a−I(a)]=F. Symmetry of I and 0<F<c turns this supremum into Lambda(c−F), proving the fixed-point description.

**Exact evaluation rule.** For numerical evaluation the Perron root is the solution above rho max(exp(theta),exp(−theta),1) of
```
1=(1−rho) sum_i pi_i z_i/(lambda−rho z_i), z=(exp(theta),exp(−theta),1).
```
This is the rank-one secular equation. In the limit p→infinity through the permitted primes, c→log 4 and Lambda(theta)→log((2+exp(theta)+exp(−theta))/4). Putting y=exp(F) in the limiting fixed point gives 15y²−8y−16=0, hence y=4/3. This last limit is conditional only on tending through any unbounded sequence of admissible primes; the result does not prove such a prime sequence exists.
