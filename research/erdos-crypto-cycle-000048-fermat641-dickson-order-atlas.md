# Cycle 115/223 — 000048: First composite Fermat factor641, exact Dickson trace order atlas

Pinned 000048 title inspires decomposing finite linear blocks under an invariant rather than any cryptographic task. Pure cyclic difference/finite-field mathematics; extends [cycle047 Fermat/elliptic norm clocks](https://github.com/eliottcassidy2000/math/commit/e990faef44dd0fe8cdd5c07db21b188a27d54e62).

**Theorem.** Let n be odd dividing q+1 with q=2^h. All nonconstant simple Fourier factors of circular binary difference T=1+S have a complete order atlas computable by two divisor Möbius inversions of half-degree Dickson-polynomial gcds. For the known first composite Fermat factor641 (dividing 2^32+1), the ten degree64 blocks distribute precisely into 3,3,4 blocks of temporal periods 550614807219, 917691345365, 2753074036095. Two independent exact computations agree.

## General Dickson compression
Over F2 define D_0=0,D_1=X,D_(m+1)=X D_m+D_(m−1). For any nonzero z, induction gives D_m(z+z^(-1))=z^m+z^(-m). For odd m this polynomial has only odd-degree monomials, so D_m(X)=X P_m(X)^2 with P monic degree (m−1)/2. Its roots are exactly z+z^-1 for nonidentity m-th roots of unity, identifying inverse pairs. Indeed all (m−1)/2 such trace values are distinct (the quadratic has precisely z and z^-1 as roots), nonzero, and root inclusion plus degree proves the assertion, including squarefreeness of P_m.

For m|n, every such t lies in F_q. For d|q−1 define
```
A(m,d)=deg gcd(P_m(X), X^d−1), P_1=1.
```
This is an exact count of trace values whose originating root order divides m and whose own multiplicative order divides d. Let
```
B(m,d)=sum_(u|m) sum_(v|d) mu(m/u) mu(d/v) A(u,v).
```
Then B counts those with both *exact* orders. For primitive m-root z, the Fourier block degree is f_m=ord_m(2) and there are 2 B(m,d)/f_m blocks of temporal period m*d: each trace gives two roots, and scalar 1+z has (1+z)^(q−1)=z^-1 and (1+z)^(q+1)=t. Since gcd(q−1,q+1)=1, its order is the product of the two coprime orders. This handles composite n as well as prime n, and avoids constructing F_(q²) when a half-degree trace polynomial suffices. Complete binary cycle counts follow by choosing zero/nonzero in each degree-f_m Fourier block and taking lcm of occupied block orders.

## Exact 641 table
Here q=2^32, and ord_641(2)=64, so f_m=64 for all nonidentity roots. The Dickson P_641 (degree320) coefficient bitmask (hex, low bit = constant coefficient) is
```
1d1010001000000010000000000000000d1010001000000010000000000000001d101000100000001
```
q−1=3*5*17*257*65537. Compute gcds for all32 divisors and invert by subtraction of counts of proper divisors (m=641 prime). Only three trace orders occur:
```
d                      #trace roots   degree64 blocks     period 641*d
858993459=(q−1)/5             96           3              550614807219
1431655765=(q−1)/3            96           3              917691345365
4294967295=q−1               128           4             2753074036095
```
Total320 trace roots,640 nonconstant root sites,10 field blocks. All orders carry 641 but two named block classes omit distinct norm primes3 and5. Their lcm is the full period 641(q−1). This is a genuine Fermat factor phase split.

Replay using polynomial bitmasks over F2:
```
D0,D1=0,2
repeat m−1 times: D0,D1=D1,(D1<<1) XOR D0
P=square_root_bitmask(D1>>1)  # take coefficients at even exponents
for d among divisors(q−1) in increasing order:
  A=degree(poly_gcd(P, poly_pow_mod(X,d,P) XOR 1))
  B[d]=A−sum(B[e] for e proper divisor d)
```
Independent field check: use F2[X]/(X^64+X^4+X³+X+1), primitive coefficient mask hex1000000000000001b. Verify X has order2^64−1 by exponent tests for the factorization 3*5*17*257*641*65537*6700417, generating all nonzero elements. Set zeta=X^((2^64−1)/641), select ten representatives of exponent multiplication-by2 orbits modulo641, and compute order of 1+zeta^a by divisor reductions. This independently reproduced the 3/3/4 counts. No field-irreducibility assumption is needed beyond the exact primitive order certificate.

Across the binary recurrent space of 641-site tapes, the two proper period classes have (2^192−1) states each; full-period states number 2^640−1−2(2^192−1). Divide by the corresponding periods for exact orbit counts. Add the all-zero fixed point. Every positive integer scale multiplies nonzero-cycle counts, by our nonlinear periodic maximum principle.

## Fresh historical roots and local peer connection
- [November Fermat module/Dickson preregistration E1](https://github.com/eliottcassidy2000/math/commit/b91157e81d00e17e59fff3522b96c1d83768d898): actual prime-power-plus-one modules now have a direct cyclic difference period atlas.
- [October exact Q(N) recursion and certificate minors](https://github.com/eliottcassidy2000/math/commit/777a38d857c631087c6b58ee80ee9dd69f550696): here a degree-half polynomial recursion + exact gcd certificates avoid enumerating field blocks.
- [July Chebyshev/trisection synthesis THM1335](https://github.com/eliottcassidy2000/math/commit/2dccc2d101844b69bb92f89a791bba4dd9031a9b): Dickson projection z+z^-1 is the characteristic-two trace analogue, actual inverse-pair gluing rather than an asserted equality of theories.
- [Our Fermat spatial/temporal gcd and elliptic norm counts](https://github.com/eliottcassidy2000/math/commit/e990faef44dd0fe8cdd5c07db21b188a27d54e62). Peer norm-one oval cap and tensor intersection discussions reinforce retaining both spatial order m and scalar norm order d. This is an exact first composite Fermat factor clock, not a proof no more Fermat primes exist.
