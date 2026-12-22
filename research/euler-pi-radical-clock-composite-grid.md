# A single composite grid for the radical clock

This extends [Hadamard's prime grid](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7) and the missing-digit denominator perspective of [Kominers](https://arxiv.org/abs/2604.11282). Let y=u/q be reduced, (q,10)=1, q>1. Put D=ord_rad(q)(10), s=gcd(q,10^D−1), and M=q/s. Then the full period of y splits into D disjoint grids of size M; in particular
    { {10^(jD)y}: 0≤j<M } = { {y+j/M}: 0≤j<M }.
The chronological order of the grid is not asserted to be additive.

Proof. The subgroup of units mod q congruent to 1 mod s is the set 1+sZ/qZ, of order M, since each prime divisor of q divides s. The element 10^D belongs to this group and has order precisely M: at each odd p^a exactly dividing q, ordinary lifting gives order p^max(0,a−v_p(10^D−1)); those orders at distinct primes are coprime. Thus it generates the entire group. Multiplication by the invertible u only permutes the resulting additive grid. The M-step orbits starting at increments 0,...,D−1 partition the period, which is DM.

**Finite output count, with all prefix marks kept.** The fractions with a length-L clean 6/7 prefix are the disjoint union of 2^L half-open base-ten cylinders of length 10^−L. An equally spaced M-grid misses its length prediction by at most one per cylinder. Therefore the fraction f_L of cyclic starting positions with L good digits satisfies
    |f_L − (1/5)^L| ≤ 2^L/M.
A second upper bound is floor(M W_L)/M+1/M, where W_L=1/9+(8/9)10^−L is the length of their convex hull. For M>1 the explicit one-digit upper bound ceil(M/5)/M is at most 1/3, since M is odd and coprime to 5. All valid moduli M start at 3 and avoid 5, and for M≥7 the bound follows from ceil(M/5)≤(M+4)/5≤M/3. The discrepancy bound, unlike a single forbidden-digit count, controls every binary prefix simultaneously and approaches the ordinary decimal cylinder density when the wrap index grows.

**Finite exclusion from a clean approximation.** For k=floor(M/9)+1 and M>1, the first k+1 times 0,D,...,kD give distinct points of this grid. Their least enclosing circular arc has length at least k/M. If x is any 6/7-only tail, the corresponding sample points for x all belong to [2/3,7/9]; circular distance at time jD is at most 10^(jD)|x−y|. Hence
    |x−y| ≥ (k/M−1/9)/(2·10^(kD)).
Likewise in the finite-prefix bound one can use the radical stride D and composite size M in place of the single-prime last-lift stride. The tradeoff depends on M; it is not unconditionally sharper for every denominator. What is new is that all repeated prime depths are handled on one named clock, before selecting witnesses.

Example: q=3⁵·7³. Here D=6, s=3³·7, M=441, the full period is 2646, and the first-digit outside fraction is at least 1−89/441. The full period decomposes into six exact 441-point grids, not merely 3- or 7-point subgrids. The composite approximation bound uses k=50 and exponent kD=300, rather than the single-prime last-lift stride 378 or 882. There is no claim of pi approximants with this shape.

Archive connections: [named Collatz odd-table joins](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640), [cut-invariant cyclic denominator](https://github.com/eliottcassidy2000/math/commit/6a64254f06d862095d5b9e1d8bd339519dcb0ed6), and [whole-radix Prouhet checks](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54).
