# Optimize the cubic larger-sieve window at the cube root, not the packet length

The [larger-sieve conversion for fixed polynomial prime packets](https://github.com/eliottcassidy2000/math/blob/d8d5fb5981479f1df2021e646e9d41d9f70901b0/research/heraclitus_polynomial_prime_packet_larger_sieve_start_bound_20261214.md) uses all wheel primes through the parameter length N. Short launch windows do not need all of them. Optimizing the cutoff gives a stronger local clustering bound with explicit dependence on bad reduction.

Let d=2 or 3. Let F have degree d, integer coefficients and increasing offsets on a consecutive block of N parameters, and in degree 3 assume its depressed linear coefficient is nonzero over Q. Put D=|2a| in degree 2 (a the leading coefficient), and D=|6a(b²−3ac)| in degree 3. Define

    E(D) = exp(sum over p dividing D of (log p)/p).

There is an absolute constant C_d such that if C_d E(D) X^(1/d)≤N, then the number of distinct starts in an interval of width X≥2 for which **every translated label is prime and exceeds N** is O_d(E(D) X^(1/d)). The parameter origin and location of the start interval are arbitrary. This also bounds consecutive-prime packets. For fixed F and X=N^(d−ε) the new bound is O_F(N^(1−ε/d)), improving the former O_(F,ε)(N/log N) in those short windows. The assertion is about starts above the listed wheel primes, not the maximal length of a packet.

## Proof

For any cutoff Q≤N, a good prime p≤Q sees a full set of parameter residues. Write nu_p for the available starting classes. The [cubic image lemma](https://github.com/eliottcassidy2000/math/blob/31668691a6149d2d6b73008177ffd20474c85ec7/research/gilbreath_cubic_middle_prime_wheel_rank81_20261214.md) and the quadratic image formula give 1/nu_p=d/p+O(1/p²) with an absolute constant. Thus, by the elementary Mertens prime sum and absolute convergence of sum (log p)/p²,

    S(Q)=sum_{p≤Q, p∤D} log(p)/nu_p
         ≥ d log Q − d log E(D) − K_d

for an absolute K_d. If T distinct starts lie in the interval, Cauchy–Schwarz per good prime gives at least T²/nu_p−T ordered equal-residue pairs. For any ordered distinct pair, the total log weight of the primes dividing its difference is at most log X. The result is

    T (S(Q)−log X) ≤ sum_{p≤Q,p∤D} log p − log X.

Now take the least integer Q≥c_d E(D) X^(1/d) with d log c_d>K_d+1. Use the hypothesis with C_d large enough to allow rounding. The denominator is at least one and Chebyshev gives the result. One can also take the minimum of the exact quotient over all cutoffs with positive denominator; near the endpoint N the unoptimized large-sieve inequality remains available.

The coefficient cost E(D) is at most O(log(2+log(2+D))): split at Y=max(2,log D). The small primes contribute at most log Y+O(1) to log E(D), and the large primes contribute at most (log D)/Y because their logs sum to at most log D. This quantifies how much a height-varying family may pay for bad reduction. For a finite bank, union-bound the start counts with the sum of the coefficient costs, only for shapes whose cutoff fits their available parameter length.

This sparsity uses coincidences of the same start differences across all the good primes. It does not convert local admissibility into actual occurrence, extend the prime-packet duration bound, or force a contraction along the prime-2 anchored wall.
