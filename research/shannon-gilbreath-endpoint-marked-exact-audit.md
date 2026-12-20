# Exact terminal-audit law after marking both residue endpoints

[Paley separates the endpoint bit](https://github.com/eliottcassidy2000/math/blob/b6265dfa9c2c214e3c67f6908fc8819739f0731f/research/gilbreath-terminal-parity-pooling-with-endpoint-seam.md); the [unmarked weight recursion](https://github.com/eliottcassidy2000/math/blob/5d166ace89017e7dfbb9ebf5020e5aa68fdfec45/research/shannon-gilbreath-dyadic-terminal-parity-audit-law.md) then needs just one extra parameter.

Let n be a power of two and take n+1 residue signs, indexed from the right. Gap parity is the adjacent XOR, so the last fringe bit is the XOR of the two endpoints. If they differ, a terminal block containing that bit cannot be all zero. If they agree and their fixed sign is s, let the n−1 interior signs be independent with common mean z. The last k fringe bits other than the apex are the ordinary last k−1 Pascal forms on sites 0,…,n−1, with site 0 fixed. Consequently the exact conditional zero probability is
```
2^(−k+1) W_(n,k−1)(s,z),
```
where W_(n,k)(w,z) weights site 0 with w and every other site with z in the existing mask weight enumerator. The recurrence is:
```
W_(n,0)=1; W_(1,1)=1+w.
k≤n/2: W_(n,k)(w,z)=W_(n/2,k)(wz,z²).
k=n/2+l:
 W_(n,k)(w,z)=(1+wz)(1+z²)^(n/2−1)
                 W_(n/2,l)((w+z)/(1+wz), 2z/(1+z²)).
```
In the second case each pair (A,A+B) is summed over A; the marked pair contributes 1+wz if B_0=0 and w+z if B_0=1. At a zero denominator use the polynomial identity before factoring. At cap two, conditional on a nonzero gap parity word as well, subtract ((1+sz)/2)^(n−1) from numerator and denominator of the ordinary conditional probability (whose denominator before subtraction is 1). This prices the exact read tail as long as that conditioning has positive probability.

For dyadic k=K, write m=n/K, P=(1+z^m)/2, P_0=(1+s z^(m−1))/2. The nonapex zero event says all K residue-lane XORs are equal: the only unrestricted transformed coordinate is the first, whose inverse is the constant-one vector. Thus the exact probability is P_0 P^(K−1)+(1−P_0)(1−P)^(K−1). In particular for K=2 it is (1+s z^(n−1))/2. Exhaustive comparison of the general recursion at n=2,4,8,16, every k, and both endpoint signs agreed in all 60 checked instances at interior bit bias 0.27.

Adjacent XOR and the endpoint identity hold for actual consecutive primes, but the interior probability calculation assumes independent residue signs. It supplies no prime-distribution estimate. The mark specializes the first residue lane, rather than averaging away its contribution.
