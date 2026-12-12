# Rotation classes of the odd optimum order-87 banks

Use [the exact odd-width block counts](gauss_gilbreath_order87_odd_optimum_closed_count_20261212.md). Write

    A(d)=256*8^d+128*4^d+64*2^d+32.

For odd m at least 3 the number of optimal banks up to physical rotation is

    (1/(32m)) sum_(d|m) phi(m/d) A(d).

The number of labeled banks whose effective rotational period is exactly 32m is

    sum_(d|m) mu(m/d) A(d).

Dividing the latter by 32m gives the number of full-length rotation classes. Reflections are not quotiented here.

## Why the rotational quotient sees a complete short board

Every optimal bank is all-live, with exactly seven full residue segments. To see the latter, use the exact-full-mask table in the linked count: its twelve representatives all have seven one bits. Every optimum reads only complete antipodal physical pairs; otherwise removing an unused probe would improve its minimum cost. There is therefore an effective rotation cycle of length 32m (the raw physical cycle has length 64m). The vulnerable marks live on this effective cycle; opposite sites 16m apart cannot both carry a mark.

Let a rotation fix such a bank. It must preserve its exact set of seven full residues modulo 16. Any nonzero translation modulo 16 has even order and hence has exclusively even orbits: it cannot preserve a seven-set. Thus the rotation is a multiple of 16 sites. Write it as 16a. The repeated word's period divides 16*gcd(a,2m). If that gcd is odd, its period divides 16m, contrary to the antipodal constraint (there are marks). Hence the gcd equals 2d where d divides m. Pulling the bank back to its first 32d addresses gives a bank on the width-d board: since m/d is odd, the antipodal shift pulls back to 16d, and nine-site local tests pull back unchanged. Its mark count is exactly 9d. Conversely every such bank lifts, with the same exact full mask. This is equality of fixed-point counts, not just a bijection of orbit representatives.

For d=1 no new enumeration is needed: the tight-block proof at width one is the one-block twisted closure. The same local tests work (nine sites are shorter than a 16-site block); the same rank-one block matrices give A(1)=2720. For width d the number of shifts a with gcd(a,2m)=2d is phi(m/d). Burnside gives the first formula; partitioning the labeled count by least period and applying Möbius inversion gives the second. For m=3,5,9 the total rotation-class counts are 1513, 53329, and 119422297, respectively.
