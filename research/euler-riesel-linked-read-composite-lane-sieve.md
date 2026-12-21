# A composite lane sieve for the linked spectral margin

Continue [Gauss's linked two-read margin](./gauss-riesel-two-linked-spectral-reads-stable-shear.md). Let Δ_n be the minimum sup distance between the read at (1,2) of a unit shear and a linked (j,2j) read of any inequivalent unit shear at the same order n. Degenerate shears ±1 may be omitted. For sufficiently large n in the indicated classes the following are the leading constants for n^4 Δ_n, in units of (64/3)π^4, with an O(n^−2) error:
```
clock orders                                     (q;r,s)    constant
odd, 7|n, 3∤n                                    (12;8,9)    10080
even, 5|n, 7∤n                                   (7;5,5)     1152
even, 5∤n, gcd(n,7·11·13)=1                       (13;7,11)   11520
```
On the other hand along primorial orders n the scaled margin n^4 Δ_n tends to infinity, so the sharp order over all n is not attained uniformly.

## Exact finite admissibility for any bounded lane bank

The two marked observations recover sum and product of cosines. As in the linked-margin note, if the distance is at most C/n^4 with C fixed then all compared folded principal indices 1,q and r,s remain bounded in terms of C. Matching the quadratic terms forces 1+q²=r²+s². For inequivalent shears take 2≤r≤s<q; a comparison with one index 1 would either coincide or cost order n^−2. The fourth-power discrepancy is precisely 2(r²−1)(s²−1). The doubled read dominates to leading order, giving coefficient (64/3)π^4 times that discrepancy.

For any fixed candidate (q;r,s) with r<s, its eventual admissibility is exactly gcd(q,n)=1 and gcd(r,n)=gcd(s,n). Indeed multiplying by a unit preserves gcd. Conversely, if the common gcd is g, solve (r/g)u=s/g modulo n/g and lift the resulting unit to a unit modulo n using CRT on prime powers. The competitor with j=r and shear u has the claimed pair. For large n this competitor is inequivalent to q: otherwise n divides one of rq±s or sq±r, which are nonzero bounded integers since q>s≥r≥2. If r=s, the required lift lies over 1 modulo n/g. For large n it exists outside ±1 exactly when φ(n)>φ(n/g); no lift can be equivalent to q by the same divisibility test. In the even case equal even indices cannot occur: q is odd, so 1+q²=2 mod 8, whereas two even squares sum to 0 or 4 mod 8.

To check all discrepancies at most 11520, r≥9 is impossible since even with s=r the discrepancy is at least 12800. For each r=2,...,8 use (q−s)(q+s)=r²−1 with both factors having the same parity. The only admissible lane *shapes* within that cap, before imposing gcd, are
```
(7;5,5):1152   (8;4,7):1440   (12;8,9):10080   (13;7,11):11520.
```
For odd n divisible by 7 the first shape fails because q is not a unit; the second fails because 4 and 7 have different gcds with n. If 3 does not divide n the third works. For even clocks the second and third shapes have mixed lane parity and cannot occur. The first is exactly the nontrivial 5-lift already used for odd clocks: if 5|n then φ(n)>φ(n/5), and if 5∤n the candidate is impossible. If the first fails, the stated coprimality admits the fourth. These witnesses bound the candidate bank uniformly in each class, and Taylor expansion has uniform O(n^−6) remainder there, so the strict discrepancy gaps imply the claimed eventual leading constants.

For primorial n, any fixed C would give a bounded q≥2, which eventually cannot be a unit. Thus for every C only finitely many primorial orders have Δ_n≤C/n^4. This is a numerical-stability result for the finite torus-shear graphs, not a Riesel primality test.
