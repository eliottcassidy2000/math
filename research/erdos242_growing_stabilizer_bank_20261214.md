# A stabilizer-aware growing denominator bank for Erdős–Straus

**Unconditional, prescribed denominator bank only.** Let L=log log X. For primes p≤X with p≡1 mod 4, inspect the rows with x=(p+q)/4, for prime q≡3 mod 4. The number that fail all these rows is at most
`X exp(−(c_a+o(1)) L²/log L)`,
where the cutoff is q≤aL and
`c_a = integral from 0 to a/2 of min(1/2, 1−u+u log u) du`, for a=1 or 2. The function at u=0 is defined by continuity. The constants are **c_1=0.1878985963…** with the same bank as [Erdős’s score with coefficient 1/16](https://github.com/eliottcassidy2000/math/commit/d8ee1aecb6bc3c66a94536dbd18e204d91f2b712), and **c_2=0.2120419939…** with twice the cutoff. Replacing aL by a log log p is valid by first removing p≤√X and using a(L−log 2) on the rest.

This uses the [weighted Bonferroni/CRT method for the growing bank](https://github.com/eliottcassidy2000/math/commit/d8ee1aecb6bc3c66a94536dbd18e204d91f2b712), [Shannon’s all-square/mixed split](https://github.com/eliottcassidy2000/math/commit/6cf655f920a3f0ba61eca39b5b2d1992ec249697), and [Ramanujan’s explicit phase split](https://github.com/eliottcassidy2000/math/commit/c5a4d938a0a1bdd7eff0e2351aa6820fa627f95c). The subgroup approach also appears in [Dahan’s preprint, §§2.4 and 3.2](https://arxiv.org/html/2611.08717v1); the estimate here is specifically for this log-log prime bank and uses an elementary fixed-index score.

## An exact local budget in the quotient

For p>q let N=(p+q)/4, D the set of residues modulo q of all divisors of N, G the nonzero residue group and W=D/D. A failed row misses −1 in W: if actual distinct divisors d,e have opposite residues, then x=N and the two denominators p(N/d)(d+e)/q and p(N/e)(d+e)/q give a decomposition, all distinct since p>q. Let H be the multiplicative stabilizer of W. Because 1 belongs to W and −1 does not, H has odd order and lies in the square subgroup. The index d=[G:H] is even; it is either 2 or at least 6.

Each prime-factor copy outside H contributes three distinct elements {1,t,t⁻¹} in G/H. It cannot project to the involution: that would put the coset of −1 into W/H, and H-invariance then puts −1 in W. The final quotient W/H has trivial stabilizer, so each partial quotient product also has trivial stabilizer (stabilizers pass to larger sumsets). By [Kneser’s addition theorem](https://arxiv.org/abs/1303.3539), if there are b outside copies, the quotient has at least 1+2b elements. Missing the involution gives at most d−1. Thus b≤d/2−1. In particular d=2 is the all-square case, with zero outside copies.

## Grow the bank without enumerating global factorizations

Fix for now an assignment of one candidate subgroup H_q to each port. Let k be the number of ports, take R the next even integer at least 40kL, and z=X^(1/(10R)). For auxiliary primes ℓ in (log X,z], abbreviate a q-hit by p≡−q modulo ℓ and ℓ outside H_q modulo q. At each ℓ the p classes are distinct across q. They correspond to distinct prime factors in their respective rows, so at most B_q=d_q/2−1 hits may occur for each q in a failed assignment.

Give a q-hit factor t_q and all other cases factor 1. At d_q=2 take t_q=0, and there are necessarily no hits, so this case has no exponential price. At d_q>2 take a weight 0<t_q≤1, and pay B_q log(1/t_q). The characteristic function of each assignment's failures is dominated by the product of these factors times exp(C), where C sums those prices.

For a fixed integer p the product admits the even Bonferroni upper truncation at R, interpreting the subtracted weights as Bernoulli probabilities. For any tuple of r≤R auxiliary primes, CRT gives its product's mean by multiplying individual prime means; the error in its sum is at most k^r from possible choices of hit classes. Over all tuples the error is bounded by (R+1)(kz)^R=X^(1/10+o(1)). With λ the sum of the mean subtracted weights, reversing the truncation after averaging costs at most λ^(R+1)/(R+1)!. Since λ≤(1+o(1))kL, this cost is exp(−Ω(kL)) with the chosen R and a constant larger than any of the prices on that scale. Summing over all integer inputs here is sufficient for the prime bound.

By [Siegel–Walfisz and partial summation](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/), uniformly for q≤2L and any subgroup H_q,
`sum_(log X<ℓ≤z, ℓ∉H_q mod q) 1/ℓ = (1−1/d_q)L + O(log L)`.
Indeed q≤2L is in the log-power modulus range already at the lower endpoint log X; sum the log-power error over O(L) classes, and take the difference of the two logarithmic harmonic endpoints. This also proves the upper bound just used for λ.

## Optimize the score before forgetting the subgroup

Write f(u)=1−u+u log u.
- If d_q=2, the whole row costs at least L/2−O(log L).
- If 6≤d_q<L^(1/3), take t_q=L^(−1/3). The mean gain after pricing the permitted hits is at least (5/6−o(1))L.
- If d_q≥L^(1/3), take t_q=max(q/(2L),L^(−1/3)). The mean is (1−t_q)(L−O(L^(2/3)+log L)), and the price is at most (q/2)log(1/t_q). The saving is at least L f(q/(2L))−o(L), uniformly in q. Clamping t at L^(−1/3) loses at most O(L^(2/3)) in the exact optimized score.

The combined saving in every assignment is thus at least L times the sum of min(1/2,f(q/(2L))) over all bank primes, minus o(kL). Prices C are O(kL); the elementary CRT remainder remains negligible. There are at most (2L)^k subgroup assignments, since each cyclic group has one subgroup for each divisor of its order. Taking their union spends only O(k log L)=o(L²/log L), not a new sieve-scale loss. The prime number theorem in the fixed progression 3 modulo 4 evaluates the sum and gives the stated integral. If u_0 is the unique root f(u_0)=1/2 in (0,1), then c_2=(1−u_0+u_0²)/4 and c_1=5/16−(log 2)/8+(u_0²−u_0)/4.

[Replay](https://github.com/eliottcassidy2000/math/blob/6510b9cca2627bc6a64a6d89616e9228ca0b8bd1/04-computation/erdos242_growing_stabilizer_bank_20261214.js) checks the exact quotient copy budget on small prime cyclic groups, including non-safe primes, and the constants. The exponent proof is analytic and does not rely on the replay. This neither rules out individual survivors of the tested denominators nor improves an unrestricted Erdős–Straus exception theorem. [Problem #242](https://www.erdosproblems.com/history/242) remains open.
