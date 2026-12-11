# Sparse divisor-depth Gaussian banks with arbitrarily deep invisible prime powers

Follow-up to the [order-18 sparse bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797012647068759?thread_ts=1796962312.723429&cid=C0CR5PHT4LR). Let p be any odd prime, N>=2 even, t=p^N, s=(t+1)/2 and r=2(t+1)=4s. Use reads {1,4}; these are both divisor depths. Let G be the polynomial gcd of the two Gaussian binomials and A,B the respective quotients after removing it.

**Claim.** There is an isomorphism of abelian groups
`Z[q]/(A,B) = Z/(s*t) + (Z/s)^2`.
In fact the ideal is `(q+1,s*t) intersect (q^2+1,s)`. Meanwhile `(A(1),B(1))=Z`. Thus specialization at q=1 loses the entire residual obstruction, including a cyclic group of order p^N, for arbitrary p and arbitrarily large N.

## Proof
A factor Phi_d occurs in the depth-k read iff d>=2 and k mod d > r mod d; this is the carry test from the three factorial floor counts. The depth-one factors are exactly Phi_d for d>1 dividing r. All of these except d=2,4 appear also at depth four, since for d|r the test is just d not dividing 4. Thus A=Phi_2 Phi_4=(q+1)(q^2+1). Since N is even, t=1 mod 8, so v_2(r)=2. No Phi_{2^j} occurs in the depth-four read: j<=2 gives a zero depth remainder, and j>=3 has r mod 2^j a nonzero multiple of 4. Hence B is a unit modulo the common characteristic-two root of A. In particular B(1) is odd, while A(1)=4, proving the specialization claim.

Over the odd-prime localization at ell, A splits as the two comaximal factors Phi_2 and Phi_4. The only factors of B nonunits on the Phi_m block (m=2,4) have d=m*ell^j, j>=1. This follows from the disjoint prime-to-ell root orders and Phi_{m ell^j} reducing to a power of Phi_m. On that block each such factor equals ell times a unit: differentiate the numerator and denominator of Phi_m(q^{ell^j})/Phi_m(q^{ell^{j-1}}) at a primitive m-th root. The derivative ratio apart from ell is a unit, since each derivative of Phi_m at an m-th root is a unit at odd ell. (For m=2,4 the value itself is ell.)

For m=2, the carry condition is `r mod (2*ell^j) in {0,2}`, because 4<2*ell^j. Equivalently ell^j divides r/2 or r/2-1, which are adjacent. This gives exactly v_ell(s*t) factors. For m=4, the only allowed remainder is 0, giving v_ell(s) factors. None are removed by G, because the corresponding factor from A is only at index m. Thus the ideal locally at every odd prime is the claimed intersection, and both are unit at 2. Rationally both are unit, so these local tests give equality over Z. The two ideals in the intersection are themselves comaximal: they contain a power-free-of-2 integer s*t, and their sum contains 2 via (q^2+1)-(q-1)(q+1). The ordinary CRT gives the abelian group.

Examples: p=3, N=2 gives r=20, reads 1 and 4, residual Smith factors 5,5,45. N=4 gives r=164 and factors 41,41,3321. At q=1 both examples give the unit ideal. At q=-1 the residual p-part is all visible; at q=1 none is.

This is an application specific to sparse Gaussian deletion banks, not a new general Smith theory for cyclotomic products. See [Noferini and Williams](https://arxiv.org/abs/2610.19205) for that general theory.
