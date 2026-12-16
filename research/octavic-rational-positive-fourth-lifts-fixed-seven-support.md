# Rational positive octavic fourth lifts have the same minimal support {7}

2026-12-16. Extend [Euler's rational accumulation construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/208a893729d4afd49b49037910ad34f494671340/sources/octavic-rational-fourth-lifts-accumulate-at-eight.md) and the [global integral classification](https://github.com/eliottcassidy2000/math/blob/89bd46eee6c0372c4767d72ffefc369913d293e9/research/octavic-double-pell-unique-positive-return.md). We stay in the outer positive branch beta>9/2, with beta in Q∩2Z2 and the named minimal marked global field. “Lift” below means a simultaneous projective fourth-power lift with rational dyadic-unit coefficient ratios. None of these are exponent-N height claims.

## Exact rational necessity

Such a lift exists if and only if beta=8k and there are positive rational a,b with
```
8k²−1=7a²,   16k−9=7b².
```
Sufficiency is the published trace-and-norm construction (valid for rational a,b). For necessity the [global real norm and W-exchange](https://github.com/eliottcassidy2000/absolute-shtuka/blob/810a19cb4e4019c5c8e0dbabe14e284825f84ad3/sources/octavic-positive-fourth-lift-exact-double-pell-criterion.md) work unchanged: W>4, the two nonreal quadratic subfields are distinguished by their dyadic valuations, and the local ladder gives beta in 8Z2. In particular (8k²−1)(16k−9) is a rational square. Here the only change from the integral argument is to track denominators before taking the common squareclass.

Write k=u/v in lowest terms, v>0 odd. Put P=8u²−v² and Q=16u−9v. Then (P Q)/v³ is a square and both P,Q are coprime to v. Consequently v itself is a square. The identity
```
32 P = Q(16u+9v)+49v²
```
shows gcd(P,Q) divides 49: P,Q are odd, and Q is coprime to v. Since v is now an odd square, both P and Q are 7 mod 8; their common squarefree part divides 7 and cannot be 1. Thus P=7m², Q=7n² with integers m,n, proving the claimed rational equations. In particular the three quadratic subfields for *all* these rational lifts are fixed, with classes 14,−7,−2, even though the full degree-eight field can vary.

## Exact coefficient support

For every rational point in the above criterion let a,b>0. Then
```
32a² = 7b⁴+18b²+7,
32(a+b)(a−b)=7(b²−1)².
```
For any odd p other than 7 dividing the denominator of b, the first term on the first right-hand side dominates, so v_p(a)=2v_p(b)<v_p(b) and v_p(a+b)=2v_p(b) is even. When b is integral at p, so is a. The two numbers a+b and a−b cannot both be divisible by p: otherwise a and b vanish mod p and the quartic says p|7. Thus any positive valuation at such a prime is even by the product identity. At b=1, a=1 and a+b=2, so the same statement needs no zero-product exception.

Therefore U=(a+b)/2^v2(a+b), a positive rational dyadic unit, has squareclass 1 or 7. In the explicit fourth lift the cross coefficient is C=−1/(7a²r²), where the construction's dyadic-unit r is obtained from 4a(a+b)/b² by multiplying by 14a² if its 2-valuation is odd and dividing by an even power of 2. Writing a+b=2^j U, one sees r, modulo rational squares, has class aU·7^(j mod2). Thus (ar)² is a fourth power in F: after dropping rational fourth factors, the only possible factor is 49, and sqrt(−7) is in F. It follows that the same lift can always use **C=−7, not just a ratio of uncontrolled support**, by rescaling its fourth root by an element of the named field.

The fixed quadratic subfields again show that F does not contain i. As in the integral case its rational dyadic-unit fourth powers are exactly q⁴ and 49q⁴. So the possible cross coefficients are exactly −7q⁴ or −343q⁴, and the two reciprocal within-pair coefficient ratios are independently q⁴ or 49q⁴, with v2(q)=0. Every lift uses prime 7 and all others can be omitted. In particular Euler's infinite rational family can retain a *single identical normalized coefficient vector*: (1,1,−7,−7) in the ordering normalized by the first coordinate. The [local fourth-power cosets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f298a54df399fb71a1ef75a7328a80bd1d7809ac/sources/octavic-cyclotomic-rational-fourth-ratio-cosets.md) now force beta≡8 mod16 globally.

## Denominator primes

Write b=n/d in lowest terms. At p=7 a pole of b would make the valuation of 7b⁴+18b²+7 odd (the first term uniquely dominates), impossible. At p=2 b is already a unit. For any p|d, reduction of 32a²/b⁴ modulo p gives the nonzero class 7, so (14/p)=1. Finally beta=(7b²+9)/2 has reduced odd denominator exactly d² (there is no cancellation at any p|d). Therefore a denominator prime must split in Q(sqrt(14)); none is forced into the rational coefficient support.

For scale, the archived [square-block stopping-time Pell fibers](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/collatz_stopping_square_block_pell_cylinders_20261209.md) keep numerator and stopping mark separate, the [two-level Pell seam](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/nemenyi_erdos151_seam_pell_gap_spectrum_20261212.md) uses a common squareclass to count bands, and the [2047 marked genus calculation](https://github.com/eliottcassidy2000/math/blob/1cd7278f656d3e097c4724df43fb6757753d2be6/05-knowledge/results/real_quadratic_2047_prescribed_genus_matrix_split_torsion_erdos_20261212.md) distinguishes a support prime from an independently specified quadratic reading. Here one common norm forces the exact support while a different local residue chooses permissible address denominator primes.

## One exact Mordell–Weil progression, without a local filter

There is a complete parametrization using [Cremona's saturated generator row](https://github.com/JohnCremona/ecdata/blob/master/allgens/allgens.00000-09999#L1937) (blob 523f1e02d9e8bfc3d70e8235360b4150441e739e). On E: Y²=X³−236X+1104, its free generator is G=(5,7) and its torsion generator of order four is T=(26,112). In the shifted model x=X−12 the two-isogeny character sends G to −7 and T to 14. These are independent squareclasses. Hence the condition x=14 b² with b rational and nonzero means exactly an even multiple of G plus T or −T. Taking signs does not change X, so a single progression lists every outer positive rational lift once:
```
beta_n = (X(T+2nG)+6)/4,   n in Z.
```
Distinct n cannot produce the same X: the equality up to sign would otherwise force 2T+2(n+m)G=O, which is impossible since 2T is nontrivial torsion.

No additional real or dyadic filter is needed on that progression. The real formula is beta=(7b²+9)/2>9/2. If v2(b)<0 or v2(b)>0, then the right-hand side of the quartic has even valuation (respectively 4v2(b) or zero), while 32a² has odd valuation. Thus b is a dyadic unit. For odd integral representatives b modulo 256, the polynomial (7b⁴+18b²+7)/32 is integral; its residue mod 8 is 1 when beta is 0 or 8 mod16, and 7 when beta is 4 or 12 mod16. (This follows by checking the 128 nonzero odd representatives; reduction modulo 256 preserves the divided numerator modulo 8.) Thus a is a dyadic unit and beta is 0 mod8. The exact coefficient support already proved then forces beta≡8 mod16. This proves the entire progression is admissible, not merely a recurrent subsequence near T.

The first two nonintegral examples from n=1 and −1 are beta=632/121 and 536/25. They have (a,b)=(71/121,5/11) and (71/25,11/5), respectively, and the same cross coefficient −7. Their denominator primes 11 and 5 differ, but neither enters that shared coefficient.
