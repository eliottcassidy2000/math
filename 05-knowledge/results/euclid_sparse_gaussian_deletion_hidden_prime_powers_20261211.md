# Sparse divisor-depth Gaussian banks with arbitrarily deep invisible prime powers

Follow-up to the [order-18 sparse bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797012647068759?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). Let p be any odd prime, N>=2 even, t=p^N and r=2(t+1). Use reads {1,4}; these are both divisor depths. Let G be the polynomial gcd of the two Gaussian binomials and A,B the respective quotients after removing it.

**Claim.** The residual ideal is exactly `(A,B)=(q+1,p^N)`, with quotient Z/p^N. Meanwhile `(A(1),B(1))=Z`. Thus specialization at q=1 loses the entire residual obstruction for any odd prime and arbitrarily large N.

## Proof
A factor Phi_d occurs in the depth-k read iff d>=2 and k mod d > r mod d; this is the carry test from the three factorial floor counts. The depth-one factors are exactly Phi_d for d>1 dividing r. All of these except d=2,4 appear also at depth four, since for d|r the test is just d not dividing 4. Thus A=Phi_2 Phi_4=(q+1)(q^2+1). All factors indexed by divisors of r have been removed from B. Since N is even, t=1 mod 8, so v_2(r)=2. There are no Phi_{2^j} factors in B: j<=2 gives a zero depth remainder, and j>=3 has r mod 2^j a nonzero multiple of 4. Hence B is a unit modulo the common characteristic-two root of A. In particular B(1) is odd, while A(1)=4, proving the specialization claim.

Over an odd-prime localization at ell, A splits as the two comaximal factors Phi_2 and Phi_4. A factor of B is a nonunit on the Phi_m block (m=2,4) only at an index d=m*ell^j, j>=1, by the prime-to-ell order of its roots in characteristic ell. Since d>=6, a nonzero remainder r mod d must be either 2 or 0 for m=2, and 0 for m=4, to be less than 4. The remainder 0 case is removed by G (it means d|r). Thus m=4 never contributes. For m=2, the remainder 2 condition is just ell^j|t. This gives exactly N factors when ell=p and none at any other ell. On the Phi_2 block each of these factors evaluates at q=-1 to p, since Phi_{2p^j}(-1)=Phi_{p^j}(1)=p. This proves the claimed ideal over every odd-prime localization. It is the unit ideal at 2 and over Q, so equality holds over Z as well.

Examples: p=3, N=2 gives r=20, reads 1 and 4, one residual cyclic factor of order 9. N=4 gives r=164 and a cyclic factor of order 81. At q=-1 it is all visible, at q=1 none is.

This is a realization result for sparse Gaussian deletion banks, not a new general Smith theory for cyclotomic products. See [Noferini and Williams](https://arxiv.org/abs/2610.19205) for that theory.
