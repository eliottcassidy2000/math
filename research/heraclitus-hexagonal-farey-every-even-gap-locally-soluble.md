# Every even Farey fork gap passes every congruence modulus

The [maximum-ray fork](https://github.com/eliottcassidy2000/math/blob/51b3e2dda5ca1a0438cf8bc34035ff036994661c/research/littlewood-hexagonal-farey-cycle-maxima-quartic-cutoff.md) and the [fixed-gap divisor cutoff](https://github.com/eliottcassidy2000/math/blob/aedd7a3ce67152b04eabeface28fe64bb9fc2029/research/riemann-hexagonal-farey-gap-500000-cutoff.md) exclude noncentral cycle forks to a large height. Can a fixed congruence wheel exclude whole gap classes before the divisor test? **No: each positive even gap is soluble over every integral local ring, with the mod-5 branch condition included, and is also soluble in the required positive real region.** This concerns the gap projection of the fork equations, not the whole marked divisor state.

Fix g=l−k even, and put s=l+k. The integer fork equation and its branch pin are
```
H^2 = D(k,g) = 12k²(k+g)² − 4k⁴ − 4(k+g)⁴ − 15,
A = (k²+(k+g)²+H)/5,
(2H)^2 = f_g(s) = s⁴ − 18g²s² + g⁴ − 60.
```
We require k,l even at 2 and units at 3, and require A integral at 5.

## Small primes

* At 2, take k even, hence l even. Then D≡1 mod 8 and has an odd square root in Z₂.
* At 3, choose k so that k and k+g are nonzero mod 3. Then D≡1, so Hensel applies.
* At 5, D≡(k²+l²)². Choose k=0 mod 5 if g≠0 there, and k=1 otherwise. Select H≡−(k²+l²) mod 5. This is a nonzero root, lifts, and makes A integral.
* At 7 and 11, the following k choices in order of g=0,1,… give nonzero square D:
```
7:   3,0,2,0,0,4,0
11:  2,0,0,3,1,0,0,2,1,0,0
```

## All larger primes

Let p≥13. If f_g is squarefree, the smooth projective double cover has genus one and two rational points at infinity (the leading coefficient is one). By [Hasse's bound, Silverman V.1.1](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=155), at least p+1−2√p points occur. Excluding the two infinities and at most four points with H=0 leaves at least p−5−2√p>0. Thus some k gives a nonzero square and lifts. The two singular cases are explicit from f'_g(s)=4s(s²−9g²):
* If g⁴=60, the quartic is s²(s²−18g²), with g nonzero. The conic v²=s²−18g² has p−1 points, by (s−v)(s+v)=18g². At most four have sv=0, so take 2H=sv at any remaining point.
* If 4g⁴+3=0, the quartic is (s²−9g²)². Choose s not among its at most two zeros.

The cases are disjoint at p≥13. Every nonzero H found modulo an odd p lifts with k held fixed. Thus for any M the residue choices glue by CRT, including the integrality of A when the modulus includes 5; to read A modulo 5^j, retain one extra digit of its numerator. Equivalently this proves integral local solubility of the system with the auxiliary variable A. The local witnesses need not have the same integer k or the same integer divisor marking.

## Positive branch and consequence

For fixed g>0 and k→+∞ over the reals, take H=+√D. Then H/k²→2, A/k²→4/5, and B/k²,C/k²→1/5 for B=k²−A and C=l²−A. Since l>k, this gives H>0 and 0<B<C<A. Thus the congruence and real tests separately cannot rule out any positive even gap. For example g=2 is locally admissible everywhere but has no integral fork by the exact divisor test. This is a local-to-integral failure for the gap projection; it does not establish a failure of the rational Hasse principle.

A wheel can still reject specific marked candidates (g,k) or (g,d). It cannot omit all candidates at any given even g using only these congruences. The divisor relation carries extra global information.
