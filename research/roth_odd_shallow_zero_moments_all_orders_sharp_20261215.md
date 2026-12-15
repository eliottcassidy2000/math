# The odd shallow-slip count is now sharp at every order

For k≥1 and no deeper tape, exactly the positive multiples of Nₖ=2^(k+v₂(k!)) occur as counts of odd 2-adic inputs whose first k power sums all vanish. In particular the previously open six-moment count is **1,024**, not 2,048, and the construction is unpaired. At order eight the sharp count is **32,768**. These are local cancellations over Z₂ (or to arbitrary finite precision over the ordinary odd integers), not source-admissible Roth counts or a global shtuka.

## Necessity: the marked binomial test

Use [Ramanujan's lower bound](https://github.com/eliottcassidy2000/math/blob/05b342ee0ab6ed1d65f8cc0203fbfd7d7bf81869/research/ramanujan_roth_odd_shallow_zero_fifth_seventh_ninth_exact_20261215.md). Put z=(x−1)/2. The vanishing moments say that summing any polynomial of degree at most k on the z_i is N times evaluation at −1/2. For the integer-valued polynomial binom(z,k), that right side has valuation v₂(N)−k−v₂(k!), because its numerator after extracting powers of two is odd. Thus Nₖ divides N.

## A single chart works in every degree

For k≥2 put a=ceil(log₂ k), B=2^a, and let A_j denote the primitive with A_j(0)=0 and A_j'(z)=binom(z,j−1), j=1,…,k. Start with a seed containing one marked copy of each r=0,…,k−1. Move just those entries, by z_r=r+Bh_r. The normalized change in the A_j moment is
```
G_j(h) = sum_r [A_j(r+Bh_r)−A_j(r)]/B.
```
Explain integrality as follows. On polynomials, d/dz=log(1+Δ), where Δ is forward difference; Δ lowers the Newton binomial index by one. The coefficient of h_r^m is B^(m−1)/m! times D^(m−1)binom(r,j−1), with D=d/dz. Each occurrence of D contributes denominators with valuation at most a−1 since its Δ-exponent is at most k−1<B. The resulting coefficient has valuation at least (m−1)−v₂(m!)≥0. This is a bound on the polynomial coefficients in h, not just on values.

Modulo two, replace each h_r^m by h_r. The m=1 contribution is the row binom(r,j−1); all m≥2 contribute only integral combinations of lower Newton rows after the same bound term by term in Δ. Thus the first-bit function is a lower-triangular row modification of the unimodular binomial evaluation matrix at r=0,…,k−1. The Jacobian of G has entries binom(r+Bh_r,j−1), congruent to binom(r,j−1) modulo two by the binary binomial digit rule, since j−1<B. Both matrices are invertible. Solve the first bit by the function matrix, then solve each subsequent bit by the Jacobian and a correction 2^s times a binary vector. This is a bijection onto Z₂^k for these normalized A reads.

## Explicit nonnegative seed

Set N=Nₖ, and let M=2^(a+v₂((k−1)!)+floor(log₂ k)). Integrating the polynomial for A_j shows its coefficients in the monomial, and therefore Newton, basis have denominator valuation at most v₂((k−1)!)+floor(log₂ k): use (j−1)! and the denominators from integrating degrees 0,…,j−1. Thus if all k+1 Newton sums on the seed equal N binom(−1/2,j) modulo M, the A_j target residual belongs to B Z₂ and the chart applies. These targets are 2-adically integral for j≤k by the same valuation calculation as the lower bound.

Use counts c_r at the integers r=0,…,k, and solve
```
sum_(r=j)^k c_r binom(r,j) = N binom(−1/2,j) mod M
```
backward from j=k to j=0. Take the least nonnegative representative of each c_r. If a marked count c_r=0, add M at that r; other entries remain unchanged. All counts are now at most M and the total is congruent to N mod M. If N≥(k+1)M, pad with copies of zero to make the total exactly N; they only change the zeroth Newton sum by a multiple of M. The inequality holds for k=8 and every k≥10. Indeed the exponent of N/M is k+v₂(k)−ceil(log₂ k)−floor(log₂ k), and for k≥13 one can use k−1≥3 log₂(k+1); k=8,10,11,12 are direct.

For k=2,4,6,7,9 the following small certificates use the least residues from the backward solve. They are all positive and have total at most N. The extra zeros, if needed, are included in the count at r=0.
```
 k       M    counts at 0,1,…,k (before padding)
 2       4    3,2,3
 4      32    27,28,26,12,3
 6     256    187,138,49,124,141,154,231
 7     512    291,345,403,81,449,3,393,83
 9   16384    1569,11677,8020,13940,5582,8838,1316,2788,7577,4229
```
At k=1 use +1,−1. At k=3 use eight pairs ±x: seven x²=1 and one x²=−7, which is a square in Z₂. At k=5 the cited pair construction uses 128 pairs with x²=1+8t, with 126 t=0 and the two t=−8±√(−63); these have first two moments −16 and 2. Those three cases need no factorial chart.

The unique chart corrections make the sums of A_j exactly N A_j(−1/2). Since the A_j have distinct degrees and nonzero leading coefficients, these identities together with the count give the desired polynomial evaluation on every degree ≤k. Return to x=1+2z. Concatenation gives exactly all positive multiples of Nₖ.

For the k=6 replay, the six h_r modulo 256 are (215,143,246,118,35,43). Continuing to 100 bits yields ordinary odd representatives with six moment valuations (105,108,105,109,105,108), checked by direct exponentiation. The proof only needs the seven seed counts and the unit chart.

## Archive reuse and limits

- [Euler's factorial marked chart](https://github.com/eliottcassidy2000/math/blob/1e85734b9d14141bcda492b65e8301d8533439c9/research/five-dyadic-moments-factorial-marked-chart.md) distinguishes the function matrix at the first bit from the Jacobian. Here log(1+Δ) gives that distinction uniformly, including powers of two in the Taylor expansion.
- The [marked Hermite puncturing translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) suggests separating the fixed support from the marked controls. Here the triangular count solve sets the support, and only k marked entries move.
- [Littlewood's rational-jet / Fermat-scalar split](https://github.com/eliottcassidy2000/abstract-structures/blob/89c8af4bba3888ad260d219e065756df1c96c128/abstract-concepts/first-witt-carry-rational-jet-fermat-constant.md) keeps the scalar residual instead of flattening it. Here the rational target at −1/2 is retained until the one integral Newton obstruction on the count is paid.
- The [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguishes local realizability and permitted transport. The count theorem neither puts these multiplicities in the original terminal spaces nor controls the height of representatives across primes.
