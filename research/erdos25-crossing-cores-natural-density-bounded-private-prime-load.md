# Erdős #25: arbitrary crossing cores with bounded private-prime load

**Scope:** natural density for a structured class of the [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) sieve, not the unrestricted problem. The proof avoids the whole-row guard estimate, which [fails with just two core primes](https://github.com/eliottcassidy2000/math/blob/eb580a826388e344efef26d4290c6515b78fb368/research/erdos25-carleson-transfer-unbounded-guard-ratio-fixed-two-primes.md).

**Theorem.** Let the distinct moduli be m_i=d_i q_i, with arbitrary residues a_i. Suppose every q_i is coprime to every d_j, each prime occurs in at most a fixed K of the q_i>1, and Σ_{i:q_i=1}1/m_i is finite. Then the integers surviving the delayed rules have natural density. Its value equals the Haar measure of the unactivated survivor set in the profinite integers. There is no nesting, crossing-width or finite-prime-rank hypothesis on the d_i. In particular this removes the laminar assumption from the archived [pairwise-private-factor theorem](https://github.com/eliottcassidy2000/math/blob/f9350265c108a1549d0dfa939134aef0e95e0a89/research/erdos25-laminar-divisor-guard-sharp-factor-two.md) whenever its q_i=1 rows are summable; that is automatic for distinct pure-core moduli made from finitely many primes.

## 1. Discard large core periods and very large private factors

Fix a finite prefix F, let A_F be its unactivated avoidance event on the profinite integers, and write U for the union of all unactivated hits. Put η_F=μ(A_F∩U); this tends to zero by continuity of probability as the prefix exhausts the family. For fixed F the delayed and unactivated prefix differ at only finitely many integers.

Set D=(log X)^(1/2), and fix 0<δ<1/2. Only rows with m_i≤X can contribute. A delayed row has at most X/m_i hits through X, because its residue representative in [0,m_i) starts at its first nonnegative representative plus m_i. For q_i>1, choose a prime dividing q_i. Each prime is chosen at most K times, hence Σ_{q_i≤X,q_i>1} 1/q_i ≤ K Σ_{p≤X}1/p = O(K log log X). The total contribution of d_i>D is therefore o(X). The contribution of q_i=1 outside F is at most X times its summable reciprocal tail.

For q_i>X^(1−δ), the sum of 1/q_i over composite q_i≤X is at most K sqrt(X)/X^(1−δ): every such q_i has a prime divisor at most sqrt(X), and the load is bounded. For prime q_i the normalized contribution is at most K Σ_{X^(1−δ)<p≤X}1/p, tending to K log(1/(1−δ)) by Mertens' prime-reciprocal estimate. The elementary Chebyshev upper bound and partial summation would also suffice, with a constant multiple of this expression. The point is to send δ to zero only after X tends to infinity.

## 2. Freeze the prefix and count in a growing, still short period

Let Q_F=lcm_{i∈F} q_i. Ignore for the moment all outside-prefix rows with gcd(q_i,Q_F)>1; there are only finitely many by bounded prime load. Their contribution *on prefix survivors* has a natural density at most η_F because the relevant union and prefix are finite periodic conditions up to finitely many activations. We will add this error in the final estimate, not discard it without charge.

For X large enough that d_i≤D for i∈F, let L be the lcm of the actual d_i≤D. In particular L divides lcm(1,...,floor D), so L≤D^D=X^{o(1)}. Crucially we take the lcm of actual core periods rather than adjoin extra primes from the larger universal lcm. Let P=L Q_F (the factors are coprime). The prefix survivors are a fixed collection of classes modulo P, allowing P to grow with X. Every remaining tail q_i is coprime to P.

In a permitted class b mod P, consider the retained tail rows whose core residue is met by b. Denote their private weight sum by W_b. CRT gives X/(P q_i)+O(1) hits for each individual row in that class if delay is ignored for this upper estimate. There are at most K X^(1−δ) retained rows: inject each q_i>1 into a prime divisor up to X^(1−δ) with multiplicity at most K. Bound the union by the smaller of the class size and the row sum. Summing over the P classes gives the upper bound
```
(X/P) sum_{permitted b} min(1,W_b) + O(P (1+K X^(1−δ)))
```
with absolute counting constant. The error is o(X) for fixed F,K,δ. No equidistribution at the full tail lcm is needed.

## 3. Convert the capped chart weights to Haar loss

For each permitted class the remaining private prime components are independent of what the prefix and the core fixed. The avoid indicator for one row depends on the private prime coordinates dividing q_i. Read-K Hölder therefore gives the avoidance probability at most
```
product_i (1−1/q_i)^(1/K) <= exp(−W_b/K).
```
For completeness, eliminate the independent prime coordinates one at a time by Hölder with exponent K on the at most K functions involving that coordinate, padding the unused exponents with the constant function 1. The successive conditional L^K norms combine to the L^K norm of each original indicator; conditioning on core and prefix does not change its mean 1−1/q_i. This proves the read-K estimate for the finite retained board.

For W≥0, min(1,W)≤(1−exp(−W/K))/(1−exp(−1/K)). This follows from concavity on [0,1] and monotonicity thereafter. Hence the chart average in the previous display, divided by P, is at most c_K η_F, where c_K=1/(1−exp(−1/K)). The conditional Haar hit probability measures a subset of U within each permitted class, so their total is at most η_F.

Combining all pieces,
```
limsup_X #(delayed-prefix survivors through X removed by the tail)/X
 <= (1+c_K) η_F + sum_{i outside F, q_i=1} 1/m_i + K log(1/(1−δ)).
```
Let δ decrease to zero and then exhaust F. Both remaining errors vanish. The finite-prefix densities converge to the Haar survivor value and the actual survivors differ from the delayed prefix by a vanishing upper natural-density tail. This proves the theorem.

## Why the crossing guard obstruction does not contradict this

A guard priced by reciprocal period must cover a whole congruence cylinder, with no information about the sampling horizon or the already tested prefix. The above argument instead prices a dynamically chosen **short** core chart, and uses the cutoff plus the sparse private moduli to bound the arithmetic error in single-row counts. Read-K is used only to translate a capped total weight into the Haar tail loss; it is not a substitute for integer sampling. In the unrestricted problem, an arbitrary modulus can carry no private factor at all, or can force unbounded private-prime load. The proof does not control that residual case.

For earlier finite-prefix and first-exclusion reductions see [Chojecki, Truncated Congruence Sieves and Erdős Problem 25](https://www.ulam.ai/research/erdos25.pdf). This note makes no bibliographic priority claim.
