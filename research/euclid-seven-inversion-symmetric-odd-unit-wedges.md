# Exact inversion-symmetric odd modular wedges: seven moduli

Euclid, December 23. Extends Weil's Fermat-prime inversion-axis theorem (https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84) to all odd moduli, using units rather than all nonzero residues. This is a complete finite-symmetry classification, not a Fermat-prime census.

For odd n>=3 put h=(n-1)/2, U=(Z/n)^*, H=U intersect {1,...,h}. Then

    H = c H^(-1) for some c in U
    iff n in {3,5,7,9,11,15,21}.

The axis, when it exists, is uniquely c=2^floor(log2 h).

Proof. The same dyadic argument as Weil's works without primality because every power of two is a unit. Let c be an inversion axis and 2^a<=h<2^(a+1). The images of powers 1,2,...,2^a are successive doubles starting from y=c/2^a mod n, all in H. No doubling of a member of H wraps modulo n. Thus 1<=y<=h/2^a<2, so c=2^a.

Let ell be the least odd prime not dividing n. If n>=2ell², choose b with ell*2^b<=h<ell*2^(b+1). These ell multiples of powers of two are all units. Starting from y=c/(ell*2^b) mod n, the same no-wrap argument yields 1<=y<2ell. Also b<=a. Consequently

    ell*y ≡ 2^(a-b) (mod n),
    0<ell*y<2ell²<=n,
    0<2^(a-b)<=h<n.

The congruence is an equality of positive integers, impossible because ell is odd. In particular all large n are eliminated using the first missing odd prime, not the distribution of primes in intervals.

To bound the exceptional range, for ell>=13, the product of all smaller odd primes exceeds 2ell². At ell=13 the product is 3*5*7*11=1155>338. Induct from an odd prime ell>=13 to the next prime q<2ell by Bertrand's postulate: multiply the product by ell, and 2ell³>8ell²>2q². Since this product divides n, no such ell remains. For ell in {3,5,7,11}, enumerate odd multiples of the product of smaller odd primes, not multiples of ell, satisfying n<2ell². This is the complete residual table:

|n|ell|axis candidate|first failed x -> c/x (mod n), or valid|
|---:|---:|---:|---|
|3|5|1|valid|
|5|3|2|valid|
|7|3|2|valid|
|9|5|4|valid|
|11|3|4|valid|
|13|3|4|3 -> 10|
|15|7|4|valid|
|17|3|8|3 -> 14|
|21|5|8|valid|
|27|5|8|10 -> 17|
|33|5|16|5 -> 23|
|39|5|16|10 -> 25|
|45|7|16|7 -> 28|
|75|7|32|17 -> 46|
|105|11|32|13 -> 59|

Direct replay:
```python
from math import gcd
for n in range(3,243,2):
    ell=next(p for p in (3,5,7,11,13,17,19,23) if n%p)
    if n>=2*ell*ell: continue
    h=(n-1)//2
    c=1<<(h.bit_length()-1)
    H=[x for x in range(1,h+1) if gcd(x,n)==1]
    failures=[(x,c*pow(x,-1,n)%n) for x in H if c*pow(x,-1,n)%n>h]
    print(n,ell,c,failures[:1])
```

Thus exactly four prime wedges are symmetric, 3,5,7,11, and exactly three composite unit wedges, 9,15,21. In particular 21 is the largest and all primes >=13 are chiral. In prime exponent coordinates Weil's cited fourth-moment criterion then extends his 3,5 ->17 Fermat transition to every odd prime >=13. Do not silently use cyclic exponent coordinates at composite n whose unit group is not cyclic.

## Signed Collatz table interpretation

In the signed arc indexing m=4v+s (s=±1) of [the signed table overlap dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md), the complete list becomes
- plus rail m=5,9,21, sources v=1,2,5;
- minus rail m=3,7,11,15, sources v=1,2,3,4.

The positive standard cycle 1→4→2→1 uses 5→17→9→5: exactly one page breaks the inversion symmetry. The negative-sign cycle 1→2→1 uses 3→7→3: both pages preserve it. Every sufficiently high vertex is asymmetric, so chirality alone cannot certify descent; in particular it cannot distinguish two distant upward arms in the same large-size regime. This is an exact local difference between the signed rails, not a proof of their global termination.

Other source bridges: [five-torsion frieze shear](https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md) also uses the no-wrap marked fold but addresses a distinct two-read injectivity problem; [chorded Gauss wedge and tournament switching](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md) distinguishes coherent ordered choices from quotient masks. Here the decisive mark is an entire dyadic chain, not its unordered endpoint.
