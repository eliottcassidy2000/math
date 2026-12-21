# Erdős #25: bounded ownership of prime divisors suffices for natural density

**Scope:** a structured positive result for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not the unrestricted conjecture. It strengthens the [bounded-private-load proof](https://github.com/eliottcassidy2000/math/blob/60f8184f48d335c3884a97cd16d7ee9749e065b8e/research/erdos25-crossing-cores-natural-density-bounded-private-prime-load.md) by removing disjointness between the core and the marked primes. A prime can recur without limit in other rows' core parts, and can appear to higher powers in its own row.

**Theorem.** Outside a set of rows E with Σ_{i∈E}1/m_i<∞, suppose each modulus m_i can be assigned one prime divisor p_i, with each prime assigned to at most K rows for some finite K. For arbitrary residues, the delayed survivor set then has natural density, equal to the unactivated Haar survivor measure. No condition is imposed on how often a prime divides the moduli; only how often we *assign* it matters.

## Truncate a horizon, not the prime support of the family

Write m_i=d_i p_i off E. Fix a finite prefix F and write η_F for the Haar measure of unactivated prefix survivors hit by some later row. Then η_F→0. Fix 0<δ<1/2 and put D=(log X)^(1/2). As in the earlier proof, a delayed row counts at most X/m_i up to X. Outside the prefix, the total contributions after division by X are bounded as follows:
- Rows in E: their reciprocal tail.
- Assigned rows with d_i>D: at most (K/D) Σ_{p≤X} 1/p=o(1).
- Assigned rows with p_i>X^(1−δ): at most K Σ_{X^(1−δ)<p≤X}1/p, tending to K log(1/(1−δ)) by the prime-reciprocal estimate. The Chebyshev upper bound suffices to make this tend to zero when δ decreases.

This leaves at most K X^(1−δ) assigned rows, all with d_i≤D. Let P be the lcm of all retained core periods and of the finitely many full prefix moduli. Then P≤constant_F · D^D=X^{o(1)}. On each b mod P the unactivated prefix is constant, and the finitely many delayed-prefix corrections are negligible.

## Condition on the shared digits before applying Hölder

On a permitted class b mod P, a retained row is either impossible or comes with its core already fixed. Its conditional hit probability w_i is respectively zero or 1/r_i, where r_i=m_i/gcd(m_i,P). In the second case r_i divides p_i because d_i divides P: it is either 1 or p_i, **without assuming gcd(p_i,d_i)=1 or gcd(p_i,P)=1**. For r_i=p_i this is a condition on one remaining p_i coordinate in the chart n=b+Pz. Conditional Haar makes the remaining coordinates for distinct primes independent. A deterministic hit (r_i=1) just makes avoidance zero. Otherwise the largest load on any coordinate is at most K, so read-K Hölder gives conditional hit-union probability at least 1−exp(−W_b/K), with W_b=Σ w_i. Equivalently one can group by prime and row residue; the K rows sharing a residual prime may coincide, but their union is at least one Kth of their summed weights.

On integers through X in this same class, a single row counts Xw_i/P+O(1) by the linear congruence in z, ignoring delay for an upper bound. Take the smaller of class size and the sum of individual counts. The union count divided by X is bounded by the mean of min(1,W_b) over permitted b, with denominator P, plus O(P(1+KX^(1−δ))/X)=o(1). The pointwise inequality
```
min(1,W) <= [1−exp(−W/K)] / [1−exp(−1/K)]
```
bounds this chart mean by η_F/(1−exp(−1/K)). It uses only the Haar event that a permitted prefix class is hit by some retained tail row.

Thus the upper natural density of delayed prefix survivors lost to later rows is at most
```
η_F/(1−exp(−1/K)) + sum_{i∈E outside F}1/m_i + K log(1/(1−δ)).
```
Send δ to zero, then enlarge F. Finite-prefix densities and the vanishing upper tail give the claimed natural density and Haar value. No counting error is charged at the lcm of all retained row moduli.

## A modulus-only test and what it does not cover

The assignment exists with bound K exactly when every finite set of unexcepted rows has size at most K times the number of distinct primes dividing at least one row in the set. This is Hall's condition with K copies of every prime; for the infinite system take consistent finite assignments by compactness, since each row offers a finite list. In the theorem's hypotheses, one could start with composite marked factors of bounded prime load and pick one prime per factor, absorbing the rest into the cores.

For the family consisting of all positive moduli, no fixed K can pass the test after a reciprocal-summable deletion: Hall would leave at most Kπ(X)=o(X) moduli through X, whereas reciprocal summability implies the deleted subset also has counting function o(X) (bound its tail count through X by X times its reciprocal tail). Thus this criterion cannot resolve the full problem. It replaces a geometric hypothesis on crossings by an exact ownership condition and leaves the prime-poor or heavily shared remainder as the obstruction to this argument.

## Exchange the maximum load for a logarithmic tail condition

Bounded multiplicity of the assigned primes is not necessary. For the same assignment of one prime divisor outside the summable exception, suppose only that the multiset of assigned primes is locally finite and
```
lim_{δ↓0} limsup_{X→∞} sum_{i: X^(1−δ)<p_i<=X} 1/p_i = 0 .
```
Then the same natural-density conclusion holds. In particular a prime-like aggregate counting bound N(T)=#{i:p_i≤T}=O(T/log T) suffices, by partial summation, even if the multiplicity at individual primes is unbounded.

The tail condition at some fixed δ_0>0 bounds S(X)−S(X^(1−δ_0)) for all large X, where S(X)=Σ_{p_i≤X}1/p_i. Iterate down the geometric sequence of log scales to get S(X)=O(log log X), hence N(X)≤X S(X)=O(X log log X). Both are enough for the original core cutoff and the summed counting error. The very large p_i rows are charged directly to the hypothesis.

The important change is **deduplicate residual hit residues before applying the chart union bound**. On each prefix-permitted class b mod P, a deterministic tail hit makes the entire class available for the upper bound. Otherwise, retain each distinct residual residue for each p once. Write k_{b,p} for the number of such residues and W_b=Σ_p k_{b,p}/p. These residual classes describe exactly the same unactivated tail union inside b. Their individually counted sum bounds the activated union even if distinct duplicate rows have different activation thresholds. They use no more lines in the count than the original rows, so the same o(X) error applies. In the chart, avoidance is now exactly ∏_p(1−k_{b,p}/p) by CRT across *different* primes, rather than a product across rows. This yields at least 1−exp(−W_b) hit probability, and the factor needed to compare it to min(1,W_b) is the absolute (1−1/e)^−1. For deterministic hits use factor one. The combined analogue of the previous bound tends to zero by first taking the large-prime strip small, then exhausting the prefix and reciprocal-summable exception error.

For example, an assignment-count distribution placing floor(p/log p) copies at each prime in a sufficiently rapidly increasing prime list has prime-like aggregate counts and unbounded individual load. Distinct arithmetic moduli with these assigned labels can be made using arbitrary additional factors. The theorem does not assert that such a label distribution characterizes all sequences admitting natural density; it gives one quantitative ownership criterion that survives large local load.
