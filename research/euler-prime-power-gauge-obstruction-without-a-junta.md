# Prime-power Boolean gauge obstruction without a junta hypothesis

Let m=p^a be a power of an odd prime. On the middle slice of m-subsets of [2m], there is no ±1-valued function f of real polynomial degree d with 2d<m that is orthogonal to constants and to the coordinate indicators. Thus no pure cubic Boolean eigengauge exists at any odd prime-power half-weight m≥7, including the Fermat-prime half-weights 17, 257, and 65537. No assertion about m=5 or about whether there are more Fermat primes is needed.

**Integral polynomial representative.** By the Bier basis theorem, the inclusion rows indexed by the full-rank (ballot) j-subsets, for j=0,…,m, give a unimodular basis of the integer lattice of functions on the middle slice. Here a j-subset with ordered labels a_1,…,a_j has full rank iff a_i≥2i. See Chandler–Sin–Xiang, [The Smith group of the hypercube graph, §3](https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/csx_hypercube-vm2v4a.pdf). Those rows through j=d span the degree-≤d subspace over Q or R: they are independent, their count telescopes to binom(2m,d), and every lower containment row is a rational combination of degree-exactly-d rows by double counting extensions. In particular an integer-valued f of real degree d has an integral multilinear polynomial representative P of degree ≤d.

**A multiplicative reading at a missing coordinate.** Fix a label u. Sum a squarefree monomial x_B over m-sets not containing u. If u∈B the sum is zero. Otherwise it is binom(2m−1−b,m−b) for b=|B|. For 1≤b<m, this is zero mod p, by the coefficient of x^(m−b) in
`(1+x)^(2m−1−b) = (1+x^m)(1+x)^(m−1−b) mod p`.
For b=0 the sum is 1 mod p by the same identity. Thus summing any polynomial of multilinear degree <m over that face is, mod p, precisely evaluation at the formal all-zero pattern. Reduction x_i²=x_i preserves this evaluation.

Orthogonality to 1 and x_u makes the sum of f over that face zero exactly; hence P(0)≡0. But P² represents f²=1 and has degree ≤2d<m, so the same functional gives P(0)²≡1. Contradiction.

This replaces [the earlier coordinate support threshold](shannon-prime-power-halfweight-boolean-gauge-junta-obstruction.md) by a degree threshold. The same proof applies to integer f with its image contained in a residue set omitting 0, if an annihilating polynomial Q for that image has (deg Q)d<m: the functional forces Q(0)=0 mod p. For Boolean gauges Q(T)=T²−1. The method is a finite integral argument, not a theorem imported between number fields and function fields.
