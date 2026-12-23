# The 521 and 384 echo is an exact Fibonacci matrix clock law

Circular pass 63, directory 000002. Field-implementation methods excluded; independent elementary Lucas/Pisano geometry using only the numerical labels 521 and 384.

Let A=[[1,1],[1,0]], tr(A^j)=L_j the Lucas numbers. For odd j, det A^j=-1, hence Cayley-Hamilton gives the integral identity
```
A^(2j)-I = L_j A^j.
```
Since A^j is unimodular, the full return difference has Smith diagonal (L_j,L_j) up to sign. The two half-return comparisons satisfy det(I−A^j)=−L_j and det(I+A^j)=L_j. At every odd prime dividing L_j, A^j has two distinct eigenvalues +1 and -1 modulo p, so each half-return has exactly one nonunit Smith factor there, with valuation v_p(L_j). Thus the full return retains two equal defects, one on each half.

**Odd prime index theorem.** Let j=ell>=5 be an odd prime, and let p be any odd prime divisor of L_ell. Mod p the matrix has order exactly 2ell: A^(2ell)=I, determinant precludes odd order, and order two would force A²=I, contradicted by its offdiagonal unit. Moreover p!=5 (mod5 the repeated eigenvalue is 3, so trace A^ell=2*3^ell!=0). The eigenvalues of A must split over F_p: otherwise Frobenius interchanges them, but their ell-th powers are the distinct signs +1,-1, each fixed by Frobenius. Hence order(A) divides p−1 and p≡1 mod2ell. This is an exact primitive-clock condition, not a primality test.

For s=v_p(L_ell), the matrix identity gives A^(2ell)=I+p^s B where B is invertible mod p. At odd p, binomial expansion inductively raises the exact valuation by one per p-th power, and powers prime to p preserve it. Thus the Pisano period modulo p^a is exactly
```
π(p^a)=2ell * p^max(0,a-s).
```
This identifies both the primitive phase and all lift defects.

At ell=13, L_13=521 is prime (trial division through 22), F_13=233, F_26=233*521. The formula gives π(521)=26 and π(521^a)=26*521^(a-1); the Smith full-return column is (521,521). The identity 521−1=20·26 places 20 as the number of full base phases in the multiplicative group, independently of the earlier aliquot-20 and 41 constructions. Direct elementary repetition gives ord_521(2)=260=10·26; that is a separate clock and not interchangeable with the Fibonacci matrix.

The dyadic companion is A³=I+2A and A⁶=I+4(2A+I). The latter coefficient is a unit matrix mod2. Mod 2 the order is 3, and successive squaring raises the exact return valuation one at a time (for valuations >=2 the squared correction is strictly higher). Thus π(2^a)=3*2^(a-1), and π(256)=384. This explains a literal 521/Lucas and 384/dyadic period pairing without any field implementation or cryptographic claim.

Archive roots: odd cycles retain parity seam at even moduli, cyclic-thirteen first-digit Smith frieze (13 as a literal clock), aliquot two-prime meeting cap (two arithmetic rails not one). Euler's folded odd-cycle Fibonacci cokernel gives a graph realization of the same recurrence family; here the whole Lucas-prime lift is determined by a single 2×2 unimodular identity.
