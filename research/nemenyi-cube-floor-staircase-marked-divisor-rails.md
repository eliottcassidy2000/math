# One cube staircase, two readings, and its marked divisor rails

This extends the [F=U+S divisor-box ledger](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/arithmetic_braids_20260917_divisors.md) and its [tagged-copy construction](https://github.com/eliottcassidy2000/math/blob/56f8a14a941a45e863d58b1a79ad7a06f50e39b9/05-knowledge/results/trijection_reset_20261020/arithmetic.md). The cube and product tables have the same unfloored mass, but carry it across different seams.

For any integer n≥2 define C=∑_{k=1}^{n−1} floor(k³/n), B=∑_{i,j=1}^{n−1} floor(ij/n), K=(n−1)(n−2), and R=∑_{t=1}^K floor((nt)^(1/3)). Let g be the number of residues k mod n with k³≡0 mod n, including 0, and Z the number of pairs mod n with ij≡0 mod n. Then

    C = n(n−1)²/4 − (n−g)/2,
    B = n(n−1)²/4 − (n²−Z)/2,
    C+R = (n−1)K + g−1.

For n=∏ p^a, the two mark counts are g=∏ p^(a−ceil(a/3)) and Z=∑_{i=0}^{n−1}gcd(i,n), with gcd(0,n)=n. At a prime p they are 1 and 2p−1. Substitution gives, in order, (p−2)(p−1)(p+1)/4, (p−2)(p−1)²/4, and (3p−5)(p−2)(p−1)/4. The convention also works at p=2 (the third sum is empty).

## A carry on every L-shaped shell

Group the multiplication cells by k=max(i,j). The raw value on shell k is k²+2k∑_{j<k}j=k³. Write c(k) for the cube floor on that shell minus its actual product-floor sum: this is the number of carries when the residues on the shell are added and reduced mod n. Put r(j)=[kj]_n in {0,…,n−1}. The shell residue mass is 2∑_{j<k}r(j)+r(k). Reflection (k,j)↦(n−k,n−j) makes the residue mass of the opposite shell equal to 2∑_{j>k}r(j)+r(k). The two together give 2∑_{j=1}^{n−1}r(j)=n(n−gcd(k,n)). But the two terminal cube residues sum to n if n does not divide k³, and to zero otherwise. Thus one has the local conservation law

    c(k)+c(n−k) = n−gcd(k,n)−1_{n∤k³}.

For primes every reflected pair carries exactly p−2, even though the individual carries need not match. For example at p=5 the four carries are 0,1,2,3. The formula still holds at the self-reflection when n is even, with that shell counted twice.

For the two global floor totals, the equal raw mass follows by summing shells. Reflection pairs the nonzero residues to sums of n and leaves zero residues unchanged. This gives the corrections above even when a reflected cell is fixed by the involution.

## Transpose the staircase without losing its ties

For 1≤k<n put v=k³/n; the kth layer of the inverse sum counts t in [1,K] with t≥ceil(v). Its complement in that rectangle has ceil(v)−1 rows. That equals floor(v) away from integer v, and floor(v)−1 at integer v. The comparison never clips a layer: floor((n−1)³/n)=K, and ceil((n−1)³/n)=K+1. The g−1 nonzero tied sites are therefore exactly the offset in C+R. The cubic and inverse sums have the same geometry only after the boundary convention is specified.

## What the old three shapes actually mark

F counts proper nontrivial divisors, U counts the prime ones, and S counts the squarefree ones, so the archived F=U+S counts **a tagged extra copy** of prime divisors, not a disjoint union of the original sets. In the staircase, label each address k by d=gcd(k,n). The d-stratum occurs φ(n/d) times and is tied exactly when n divides d³. This applies the old exponent-box mark before collapsing the weights.

| Balanced modulus n | (F,U,S) | Nonzero tied gcd labels | Total tied addresses |
| --- | --- | --- | --- |
| p | (0,0,0) | none | 0 |
| p³ | (2,1,1) | p and p², both proper interior labels | p²−1 |
| p²qr, distinct primes | (10,3,7) | only pqr, the squarefree radical | p−1 |

Thus the cube-root tie at p²qr is on the squarefree side. In particular the old extra-copy labels p²,p²q,p²r are **not** tied. This separates the division seam from the support-copy seam, despite using the same exponent box. For the product zeros the independent local test is v_p(i)+v_p(j)≥a; for a cube tie it is 3v_p(k)≥a. These are distinct marks with different multiplicities, not interchangeable statistics.

Exact replay compared the three sums and all shell reflections for 139 moduli, 2≤n≤140 (9,730 named interior shells). At n=60 the values (C,B,R) are (52186,50595,149713), with one nonzero tied address; at 125 they are (480450,472900,1410822), with 24.
