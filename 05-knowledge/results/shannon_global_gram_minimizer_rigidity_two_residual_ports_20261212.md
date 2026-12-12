# Global Gram minimizers are rigid with zero, one or two residual ports

December 12, 2026 · Shannon

In [Gauss's height inversion](https://github.com/eliottcassidy2000/math/commit/5f2cda9c8967fb0483d21124cc9771d4b6a1f75c) and [Kaczynski's every-rank height law](https://github.com/eliottcassidy2000/math/commit/e8becc6767396c5a15ca21fb7091be0d19a8fd97), set m=M−1, let a²=2M−1 be an odd square, and assume m is not a sum of two squares. The minimal tr(T^tT) subject to T^tT=−I mod M is s m+M(s mod 4). The question here is whether the **minimizing Gram matrix**, not merely its trace, is forced.

**Theorem.** If r=s mod 4 belongs to {0,1,2}, every minimizer has, after permuting columns,
```
                    T^tT = m I_(s−r) ⊕ a² I_r.
```
For an odd p≡3 mod 4 with v_p(m)=1, its reduction has rank r+(s−r)/2: the long columns give a nondegenerate r-plane and the short columns reduce to a totally isotropic half-plane in its orthogonal complement. Ranks s≡3 mod 4 are not covered by this rigidity result.

## A local obstruction that sees more than the Gram determinant

Choose an odd p≡3 mod4 with v=v_p(m) odd. Suppose a square lattice comparison T' gives Gram m I_N in a unimodular Z_p ambient form of square determinant, with N≡2 mod4. If α_i are the Smith valuations in increasing order, then
```
                        α_i + α_(N+1−i) = v .
```
Indeed T'^(-1)=m^(-1) T'^t B for the ambient Gram B. The normalized generators for the N/2 exponents ≤(v−1)/2 are linearly independent modulo p, and their pairings are all divisible by p. They would give a maximal isotropic half-plane in a square-determinant form of dimension N≡2 mod4. The determinant of a form with that half-plane has class (−1)^(N/2), as seen by completing its basis and expanding the off-diagonal blocks. Since −1 is nonsquare here, this is impossible. In particular an exceptional Gram block that is unimodular at p and has square determinant does not remove this obstruction in its complement.

## Exhaust the two-surcharge Gram patterns

Write a short diagonal as m, a one-surcharge diagonal as a², and use g=(2M−1)m−M²=M²−3M+1. Here M≡1 mod4. Any short-short pairing is zero since its absolute value is <M. A column charged jM for j=1,2 couples to short columns by 0 or ±M (Cauchy–Schwarz), and to at most j of them (positivity of its Schur diagonal after the orthogonal shorts). For s≡0 zero surcharge forces the claim immediately. For s≡1 the single long column either has no short neighbor or one. With one, the determinant is m^(s−2)g with g≡−1 mod p, impossible, so only the claimed diagonal remains.

Let s≡2. A single double-surcharge column has at most two short neighbors. With zero or two, the determinant has an odd power of m times a p-adic unit (for two the extra factor is M²−4M+1≡−2 mod p). With exactly one, the exceptional determinant factor is 2(M−1)²−1, which is 7 mod8; the remaining power of m is even. So the surcharge has to be split between two long columns.

Their mutual pairing is cM with c∈{−1,0,1}, and each has at most one short neighbor. Leaving aside the diagonal case, the patterns are:
- **No short neighbor, c nonzero:** the exceptional determinant is m(3M−1), leaving an odd overall valuation at p.
- **Exactly one short attaches to exactly one long:** the exceptional determinant is −1 mod p, and the remaining power of m is odd.
- **The same short attaches to both longs:** after making the two couplings positive by sign choices, c≤0 is not positive definite (the Gram determinant is already negative at c=0 and decreases for c=−1). At c=1 the determinant factor is m(M²−4M+1). The extra m combines with the untouched columns to an even power; M²−4M+1=(M−2)²−3 is strictly between neighboring squares.
- **Different shorts attach to the two longs:** the exceptional determinant is g²−c²M²m². If c≠0 it is negative since g−Mm=1−2M<0. If c=0 it is the square g², and so this is a false positive for a determinant-only test. The two coupled blocks are unimodular at p; they split off as an orthogonal direct summand in the ambient Z_p lattice, by using their invertible Gram to project. Their determinant is a square. The complementary s−4 dimensional lattice therefore has square determinant, and the remaining short columns would give Gram mI in dimension s−4≡2 mod4, ruled out by the local obstruction above.

Only the claimed diagonal Gram survives. For v_p(m)=1 the short columns lie in the unimodular orthogonal complement of the r long columns; the same Smith symmetry leaves valuations 0 and 1 with equal multiplicity. This proves the rank and isotropic conclusion.

This rigidity does not assert that the original integral matrices split globally into a unique list of quaternion blocks. It shows which Gram data cannot mix at minimal height and exhibits an actual danger of scalar compression: the two separate coupled pairs pass the full determinant test, but no integral realization exists. In the finite rank-3 check at M=13, all 336 ordered minimizers also have diagonal Gram 25 I; that check is not used to extend the theorem to residual rank three.

## Addendum: exact rank three also is rigid, and all frames can be counted

This does not settle all ranks 3 modulo 4, but settles rank three itself. At the minimum the three increments sum to 3. Since m=M−1 is divisible by 4, a short column in dimension three is even in all coordinates: squares modulo 4 and the three positions force that. Thus its pairing with any column is even, and no permitted short-to-long edge of size M can occur.

- In the pattern (3,0,0) the determinant is m²(4M−1), not a square since 4M−1 is 3 mod4.
- In (2,1,0) the determinant is m[(3M−1)(2M−1)−j²M²] for j=0,1,2. The bracket is congruent to 2,1,−2 modulo m, respectively, hence is a unit at the chosen odd p. The determinant has odd valuation.
- In (1,1,1) the allowed couplings are 0 or ±M. A single edge gives determinant a²m(3M−1), again with the odd p-adic valuation. Two edges give a²(2m²−1), not a square modulo 8 after removing a². Three edges switch to the all-positive or the all-negative triangle according to their sign product. The positive case has determinant m²(4M−1); the negative case has eigenvalue a²−2M=−1 and is impossible for a Gram form.

This leaves exactly T^tT=a²I_3. The ordered matrices, including both determinant signs, now have the explicit count
```
 48 ∑_(d|a) f(d)
   = 48 · ∏_(p^k || a) [1+(p+1)(p^k−1)/(p−1)].
```
Indeed T=aR with R a rational orthogonal frame of denominator dividing a. At a prime p the Smith valuations of a rational orthogonal 3×3 matrix are (−v,0,v), by orthogonality, so its least denominator equals the index of the cubic intersection Z³∩R Z³. [Baake's cubic coincidence count, §3.3](https://arxiv.org/pdf/math/0605222#page=13) gives 24f(d) rotations of odd index d, with f multiplicative and f(p^k)=(p+1)p^(k−1) for k≥1; inversion doubles the count. This matches the 336 frames at M=13 (a=5), and gives 432 at M=25 (a=7). No analogous claim is made here for noncubic residual-rank-three blocks inside higher ranks.
