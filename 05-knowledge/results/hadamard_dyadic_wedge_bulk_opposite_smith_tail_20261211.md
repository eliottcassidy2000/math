# Opposite Smith tail of the stationary dyadic wedge symbol

The [bulk slopes](https://github.com/eliottcassidy2000/math/blob/7c388450c48cbf1a09060d2cef78be74465f5931/05-knowledge/results/hardy_dyadic_wedge_all_bulk_smith_slopes_binary_doubling_20261211.md) derive the low digits. Retain the same generic symbol as an exact matrix over the 2-adic DVR with residue field F2(z), rather than truncating it at its original visible precision. Its largest Smith exponent is **2L+1**, once. Exponents 2L and 2L−1 are absent, and its next exponent is **2L−2**, once (L≥1). The opposite tail also has an exact small-matrix reduction at every fixed precision. These are statements about the stationary generic symbol, not a new finite-wedge intercept certificate.

Let n=2^L, X be the cyclic shift, D_s the matrix of equality mod 2^s, and S_s=z^s+...+z^L. Define

    C=(I−5X)/2 · ∑_{s=0}^L 2^s z^s D_s.

Put S_(L+1)^(-1)=0. The exact scaled inverse B=2^(2L+1)C^(-1) is a circulant with coefficients indexed by i=0,...,n−1:

    B_i = ∑_{s=0}^L w_s · 5^(i mod 2^s),
    w_s = [2^(s+2)/(1−5^(2^s))] · (S_s^(-1)−S_(s+1)^(-1)).

To prove this without integral diagonalization, diagonalize only over the fraction field with roots of unity. On a character of exact order 2^r, D_s acts by n/2^s if s≥r and by zero otherwise. Thus A=∑2^s z^s D_s acts by nS_r, and A^(-1)=2^(-2L)∑2^s(S_s^(-1)−S_(s+1)^(-1))D_s. The other inverse is geometric: (I−5X)^(-1)=∑5^i X^i/(1−5^n). When multiplied by D_s the numerator sums separately over each residue mod 2^s, canceling the common denominator and giving the formula. Every prefactor 2^(s+2)/(1−5^(2^s)) is an odd unit (lift by repeated squaring). It follows that ∑_{s≥r}w_s ≡ S_r^(-1) mod 2, which is nonzero.

In particular B modulo 2 is a nonzero constant matrix and has rank one. Integrality of B then says no exponent of C exceeds 2L+1, and exactly one reaches it. For the next digit, reduce modulo 16. The coefficients have the form α+δ·bit0(i)+γ·bit1(i), where δ=4∑_{s≥1}w_s and γ=8∑_{s≥2}w_s (zero if L=1). Pivot on the unit α. The Schur complement at i,j is B_(i−j)−B_i B_(-j)/α. The product of the two deviations from α vanishes mod 16; adding the two binary indices leaves precisely

    (γ−2δ)·bit0(i)·bit0(−j) mod 16.

The valuation of γ−2δ is exactly 3, because modulo 2 the tail inverses S1^(-1) and S2^(-1) differ (or the second is absent for L=1). Hence B's next pivot is at exponent 3, once. This proves the two-digit gap and the next exponent on C.

## Exact smaller reverse strip

At precision 2^r, the coefficient period is exactly 2^min(L,max(r−2,0)). The upper bound follows from the order of 5 mod 2^r. For the lower bound when the asserted exponent m≥1, compare i=0 with i=2^(m−1): their difference is (5^(2^(m−1))−1) times a unit tail sum, and has valuation m+1<r. Since all periods of a cyclic word form a subgroup, a smaller period is impossible. Duplicate rows and columns can therefore be eliminated at fixed precision, reducing reverse-tail Smith calculations to at most 2^max(r−2,0) rows regardless of L. The cyclotomic eigenvalues also give the total Smith weight (L−1)2^L+L+2, since det(I−5X)=1−5^n and every S_s is a unit.

[Replay](https://github.com/eliottcassidy2000/math/blob/7a485d4ec5e4284e59ec90352476fd00fb67d9ff/03-artifacts/scripts/hadamard_dyadic_wedge_bulk_opposite_smith_tail_replay_20261211.cjs): direct inversion checks and full Smith digits through L=7 in an unramified coefficient field with residue degree 5. They suggest the interior digit law is a reflected copy of the low law around exponent L−1, with the highest exceptional singleton separated by the two missing exponents. Only the stated tail, exact collapse, and total weight are asserted in general here.
