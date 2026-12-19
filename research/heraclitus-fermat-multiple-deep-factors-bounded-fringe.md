# Fermat numbers: exclusion of the bounded deep fringe for three or more factors

Let M=2^n and F_n=2^M+1. Suppose F_n=D₁⋯D_k with all D_i>1, for fixed k≥3. This counts factors with multiplicities and allows composite blocks. Let r=min_i v₂(D_i−1). Define γ_k=k+2−1/k.

1. Uniformly, `M > γ_k r − log₂ k + (1−1/k)log₂(5/6)`.
2. For every fixed k≥3 and C, only finitely many indices can have such a factorization with `M−γ_k r≤C`. This is unconditional but ineffective. In particular the deficit tends to infinity along any unbounded sequence of such factorizations.
3. For k=3 and r≥12, the following finite strengthening is elementary: `14r + 8 ≤ 3M`.

The [prior two-factor depth theorem](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md) gives r<M/4 even without a third factor. The three-factor bound has leading slope 3/14. Unlike the orientation-offset sieve, this argument keeps the actual quotient at each multiplicative slot, not just neighbor residues.

## Common binary block and exact quotient

All prime factors of F_n for n≥2 are 1 modulo 2^(n+2): their doubling order is 2^(n+1), and quadratic reciprocity makes 2 a square modulo them. This [Euler–Lucas read](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) gives B=2^r≥4M. Write D_i=1+a_i B. No D_i can be 2^s+1 for 0<s<M. Indeed, the order of 2 modulo 2^s+1 is exactly 2s (any proper divisor of 2s is at most s and cannot be the order), so 2^M≡−1 would force M to be an odd multiple of s. As M is dyadic, that requires M=s. In particular a_i≥3. The finitely many small n are either prime or have no k≥3 factorization.

The product modulo B² gives Σa_i≡0 mod B, so Σa_i≥B. Also ∏a_i≥Σa_i−k+1≥B−k+1. The product of the D_i gives k<M/r and hence k≤B/2. Therefore F_n>B^(k+1)/2+1 and M≥(k+1)r. Set d=M−(k+1)r. If d≥r, statement 1 follows immediately; otherwise 0≤d<r. Multiplying `B^(k+1) 2^d+1` by `a_i^(k+1)` modulo D_i gives
    Q_i D_i = a_i^(k+1) + (−1)^(k+1) 2^d.
The right side cannot vanish: that would make a_i a power of 2, so D_i would be 2^s+1. If negative its magnitude is smaller than 2^d<D_i. Thus Q_i is a positive integer. Since 2^d≤B/2 and a_i≥3, this gives a_i^k>(5/6)B. At least one a_i≥B/k by the sum. Using ∏ a_i < 2^(M−kr) (from expanding ∏(1+a_i B)) gives statement 1.

## Excluding every bounded strip

Suppose M−γ_k r is bounded above along infinitely many rungs. By statement 1 it is bounded below as well, r→∞, and d=(1−1/k)r+O(1). All coefficients are ≳B^(1/k); reserve a largest coefficient ≥B/k. Because ∏a_i<2^(M−kr)=O(B^(2−1/k)), each of the other k−1 coefficients is also O(B^(1/k)). For any one of these smaller coefficients a, its quotient Q is bounded: divide a^(k+1)+2^d by aB+1. Pass to an infinite subsequence with fixed Q. The exact quotient then implies
    a^(k+1) ≡ Q mod 2^d.
The 2-adic integers are compact, so a further subsequence converges to α with α^(k+1)=Q. The divided difference of X^(k+1) at (a,α) tends to (k+1)α^k≠0, giving |a−α|₂ ≪ 2^(−d). Here a→∞, of order B^(1/k).

Apply the [p-adic Subspace Theorem, Theorem 5.2](https://link.springer.com/article/10.1007/s00209-026-04096-3#Sec5) with (X,Y) at infinity and (X−αY,Y) at 2, on (a,1). The product of form values is O(2^(−(k−2)r/k)) and the height is a=O(2^(r/k)); the coefficient α is algebraic. After extracting increasing r, the theorem gives a fixed rational line for infinitely many vectors (a,1). A line through the origin contains at most one point of this shape, contradicting a→∞. This proves statement 2. It does not let Q grow with r, and supplies no effective final index.

## The elementary three-factor strengthening

Let k=3, r≥12. If d≥r, then 3M−14r≥r and we are done. Otherwise take c=((5/6)B)^(1/3). The three coefficients are at least c and have sum at least B. Writing a_i=c+x_i with x_i≥0 gives ∏a_i≥c²(B−2c). Since 2c<B/8, this is greater than (3/4)B^(5/3): (7/8)(5/6)^(2/3)>3/4. The strict upper bound ∏a_i<2^(M−3r) now gives 14r−3M<2; the difference is even, so 14r≤3M. In particular d≥2r/3≥8.

Each Q_i is congruent to a_i^4 modulo 16, hence either 0 or 1 there. The only positive Q_i<16 would be 1. In that case
    a_i^4−1 = 2^d(a_i 2^(r−d)−1).
So a_i is odd and v₂(a_i^4−1)=d. For odd a_i>1, one of a_i−1 and a_i+1 then has valuation d−2, giving a_i≥2^(d−2)−1>B^(1/3) (r≥12). But Q_i=1 also implies a_i^4=a_i B+1−2^d<a_iB, a contradiction. Thus Q_i≥16 and a_i³>(95/6)B. Repeat the product bound with c=((95/6)B)^(1/3): still 2c<B/8, and now (7/8)(95/6)^(2/3)>2^(7/3). This gives 3M−14r>7 and hence 14r+8≤3M.

## Limitation

The result arbitrarily trims the high-depth fringe for k≥3. It does not force a single proper divisor, exclude shallower factorizations, or prove that F_n is composite for n≥5. Exactly five Fermat primes are known; the all-index assertion is open. Next concrete transfer test: the fixed-Q proof controls bounded deficit only; replacing fixed Q by a moving small quotient would require a new argument.
