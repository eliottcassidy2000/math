# Three Hasse centers can read more than one antipodal digit

Let p be odd, d≥1, and let the centers be 0,p^d u,p^d w with u,w,w−u units. Take Hasse packets (m,2,2), m≥1, and polynomial degree below m+4. Extend the [one-digit m=p−1 result](https://github.com/eliottcassidy2000/math/blob/30b2b95e5edd0f779fc45357aa67a8707499b36e/research/witt-wild-three-center-smith-antipodal-resonance.md) to **all** central lengths. Put
     
    A=min(d,v_p(m)),
    B=min(d,v_p(m(m+1))),
    C=min(d,v_p(m+1),v_p(u+w)).
     
There are m zero axes and four Smith losses
     
    ((m−1)d+A, md+B−A, (m+2)d+C−B, (m+3)d−C).
     
In particular C can exceed one. At p=3,m=8,d=3, the normalized pairs (1,2) and (1,8) have exactly the same residues and pairwise distance valuations, but the four losses are respectively (21,26,29,32) and (21,26,30,31).

## Proof

Remove the m literal coefficient reads at zero. In the remaining four-by-four block the degree columns are m through m+3; each satellite supplies evaluation and first derivative. A minor's base cost is d times the sum of chosen degrees minus d times the number of derivative rows. Its remaining factor is an integral normalized minor at (u,w).

* Rank one: the cheapest base (m−1)d occurs at degree m in a derivative row, with valuation v_p(m). The degree-m value row costs md and is a unit after normalization. All other base costs are at least md. Hence Δ_1=(m−1)d+A.
* Rank two: the unique cheapest choice of row and column sets is both derivatives in degrees m,m+1, with base (2m−1)d and normalized determinant a unit times m(m+1). At the next cost 2md take value and derivative at the same center in the same two degrees; the normalized determinant is u^(2m), a unit. Thus Δ_2=(2m−1)d+B.
* Rank three: the cheapest base is (3m+1)d, using both derivative rows, either value, and degrees m,m+1,m+2. The normalized determinants are units times (m+2)w−mu and (m+2)u−mw. These equal u+w ± (m+1)(w−u). Because p is odd, half their sum and difference are integral unit changes of coordinates. The smaller valuation is exactly min(v_p(u+w),v_p(m+1)). The next cost (3m+2)d already supplies a unit: use both values and the derivative at u in the same three degrees. Factoring the unit monomial at each point and subtracting its derivative times the value row reduces the normalized minor to the usual quadratic Hermite determinant, a unit times (w−u)^2. Thus Δ_3=(3m+1)d+C.
* Rank four: the [confluent Vandermonde determinant](https://rac.es/ficheros/doc/00083.pdf) at (0,p^d u,p^d w) has valuation (2m+2m+4)d. Equivalently, factor unit monomials from the four normalized satellite rows and reduce to the cubic Hermite determinant.

Subtract consecutive Δ's. The same test also explains the absence of any antipodal effect when p divides m, even though a different low-degree minor then has a deficit.

## How many digits

For A and B fixed, the full profile recovers precisely the truncated valuation C, not the actual normalized sum u+w. Fix u and the opposite nonzero residue of w, and take w uniformly over its lifts. For L=min(d,v_p(m+1))≥1 and 1≤j≤L,
     
    Pr(C≥j | w≡−u mod p) = p^(1−j).
     
Each new antipodal digit transfers one unit from the last loss to the preceding one until either the center depth or v_p(m+1) caps it. This parallels the [named prime-dilation Smith archive](https://github.com/eliottcassidy2000/math/blob/596f0d4397f13815d9c75d7d4996e3d7c6a989fd/05-knowledge/results/prime_dilation_response_20261030/README.md): a fixed determinant can conceal an exact redistribution rather than disappearance of precision. The [multicenter reciprocal shortcut](https://github.com/eliottcassidy2000/abstract-structures/blob/35e3d7b6d8da4eeb12f8ad4ddf9bf33b76faf880/abstract-concepts/witt-many-center-hermite-worst-smith-precision.md) measures the last loss, while the minors explain where the digits went. This remains local Hermite arithmetic, not global shtuka gluing.

Exact all-minors check: 19,080 matrices with p=3,5,7, m=1,…,30, d=1,2,3, u=1,2, w=1,…,2p², excluding w=0 or w=u modulo p. All four Δ values matched.

AI-assisted research.
