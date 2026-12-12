# Fermat clocks split when the minimal extension, not just the firing degree, is marked

The [arithmetic-clock exponent](shannon_graph_power_rarity_exponent_arithmetic_clocks_20261212.md) sees every prime factor of a Fermat number fire simultaneously at the same first degree. A different mark splits them exactly: for each scalar target of that degree, retain the *least extension degree needed for a power root*. The same number is the least number of repeated symplectic pairs needed if the field is not enlarged.

## General exact extension-degree law

Let M be odd, K=F_(2^d), and suppose M divides |K^*|. Write lambda=g^a for a generator g of K^*. Its class in K^*/(K^*)^M has order k=M/gcd(M,a). In the extension of relative degree b, the exponent is multiplied by
    1+2^d+...+2^(d(b-1)) = b mod M.
Therefore lambda acquires an M-th root exactly when k divides b. The same test holds for a (2^s M)-th root by invertibility of Frobenius. All roots of the scalar lie in the same minimal extension because the M-th roots of unity were already in K. Among all nonzero lambda, each k|M has frequency phi(k)/M.

This is also an exact count for degree-d irreducible target scalars. For e|d define
    T_e=(2^d-1)/(2^e-1),   b_e=M/gcd(M,T_e).
The image of F_(2^e)^* in the cyclic quotient of size M is the subgroup of size b_e. Hence the number of degree-d irreducibles whose roots have extension cost k is
    (phi(k)/d) sum_(e|d, k|b_e) mu(d/e) (2^e-1)/b_e.
The first factor divides the field-element census by the d conjugate roots, and Möbius inversion removes proper subfields. The class order is Frobenius-invariant since M is odd.

## At the first Fermat field the zero-cost chamber disappears

Take M=F_i=2^(2^i)+1 and d=2^(i+1). Write q=2^(d/2)=M-1. In K=F_(q²), the subgroup of M-th powers has size (q²-1)/M=q-1, exactly F_q^*. Since d is a power of two, every proper subfield is contained in F_q. Thus:

* No exact-degree-d scalar has extension cost 1.
* For every divisor k>1 of M, there are exactly (M-2) phi(k)/d exact-degree-d irreducibles of cost k.

For a Fermat prime only k=M occurs. For F_5=4294967297, the first field is F_(2^64) and the proper extension costs **641** and **6700417** both occur, in addition to the full cost. Their exact counts are (4294967295)*640/64 and (4294967295)*6700416/64. The original degree clock cannot detect these two chambers because its only question at the first field is whether the cost equals one, which is always false for exact-degree scalars.

## Physical meaning as a repeated-pair budget

In the symplectic power dictionary fix the scalar target lambda I on a symplectic K-space of dimension 2b. Seek a symplectic alternating operator S with S^(2^s M)=lambda I. Every eigenvalue of S is one of the scalar roots above, all of exact degree k over K; each eigenvalue primary has even dimension over its residue field, since the symplectic trace form is alternating there. Thus k must divide b. Conversely, if k divides b, use an orthogonal sum of symplectic planes over the extension of degree k and let S multiply by a scalar root on each plane. The field-trace form is symplectic over K and scalar multiplication is alternating for it, giving the desired operator after transport to the prescribed symplectic form. So the least b is precisely k. This is a local primary statement; separate marks in the physical graph can impose additional conditions.

The two tests therefore read different arithmetic: the sampled degree tells when roots of unity are available; the repeated-pair budget reads the class of the particular scalar. The latter distinguishes a composite Fermat factor from a prime one without changing its shared clock, but gives no bound on how many Fermat primes exist.

## Before the roots-of-unity clock saturates: a Wieferich gap in the extension costs

The exact minimal extension cost is available even when M does not divide Q-1, with Q=2^d. For p^e exactly dividing M put v=v_p(Q-1). If v=0, p causes no restriction. Otherwise write lambda=g^a and set s=min(v,v_p(a)) (use s=v for a=0). Its contribution to the cost is p^(e-s) if s<min(e,v), and one otherwise. The overall cost is the product of these contributions.

Indeed the existence test at relative degree b is gcd(M,Q^b-1) dividing a times (Q^b-1)/(Q-1). At p not dividing Q-1 the entire p-part of Q^b-1 is already in that quotient, so the restriction is automatic. At p dividing Q-1, lifting the exponent gives v_p(Q^b-1)=v+v_p(b); the test is min(e,v+w)<=s+w with w=v_p(b). This yields the asserted valuation and shows that every successful b is a multiple of the minimum. Distinct contributions are independent for a uniform scalar: log a modulo Q-1 has independent truncated valuations by CRT. For p^e, cost p^(e-s) has probability (p-1)/p^(s+1) for 0<=s<min(e,v), whereas cost one has probability p^(-min(e,v)).

Thus for M=p^e at the first field supporting p, the nontrivial costs fill the **top min(e,v) powers** p^e,p^(e-1),..., and skip the lower ones entirely. Here v is the Wieferich lift depth of the sampled prime. For M=81, the first base field F4 shows costs 1 and 81 only; moving to F64 adds 27, as the depth rises from one to two. The same minimal pair-budget interpretation still holds without full roots of unity: all scalar root degrees are multiples of the minimum and one root of the minimum degree exists, which is enough for the symplectic repetition construction.
