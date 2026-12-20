# Two commutator-product relators suffice: the Pfaffian-pencil threshold

This sharpens the [three-generator alias](https://github.com/eliottcassidy2000/math/blob/40b37d88afa93162d5c609d5da78e446c94ab650/research/gauss-surface-power-twins-sharp-three-generator-alias.md) and [four separate commutation checks](https://github.com/eliottcassidy2000/math/blob/b311d8477ee8454d869a775f98d51a5ccb54c945/research/fermat-gilbreath-surface-power-twins-four-commutator-separator.md). The distinction below counts central **relators**, not individual pairwise commutator checks, and uses the same four generators.

## Fourier count for two central relators

For odd p write X=F_p^D, V=X⊕X*, W=F_p², and let T on X be a direct sum of companion matrices of one irreducible polynomial of degree d≥2 dividing D. Use the class-two group G_T from [Nemenyi](https://github.com/eliottcassidy2000/math/blob/c381548f87199c3117d7d0f80747b03f80497944/research/nemenyi-gilbreath-surface-and-power-mask-palette-alias.md) with central commutator (f_j(x_i)−f_i(x_j), f_j(Tx_i)−f_i(Tx_j)). On n independent group elements a central relator is a product of commutators with exponents given by an alternating coefficient matrix R over F_p. For two matrices R,S the probability that both central vectors vanish is
```
P_T(R,S) = p^(−4) Σ_(a,b,c,e ∈ F_p) p^(−rank M),
M=R⊗(aI+bT)+S⊗(cI+eT).
```
This follows from Fourier expansion of the four scalar zero tests. Conditional on all X coordinates, averaging over the X* coordinates gives the indicator that the corresponding bilinear matrix kills the named X vector. Its average is precisely p^(-rank M). Transposes or global minus signs do not affect rank.

Over E=F_(p^d), T is multiplication by a chosen root θ. The matrix rank over F_p equals D times the rank over E of (a+bθ)R+(c+eθ)S. If the coefficient pair is dependent over F_p, the nonzero matrix reduces to a rational pencil member. If independent, the ratio (a+bθ)/(c+eθ) has degree exactly d (an invertible fractional linear change over F_p).

For one central relator there is no distinction for any n: all nonzero Fourier coefficient pairs multiply the same R by a nonzero scalar. In particular two independent central relators are minimal in this model.

## The exact four-generator classification

Take D=4 and compare d=2 against d=4, the original palette twins. For linearly independent four-by-four alternating R,S, let f(X,Y)=Pf(XR+YS), a homogeneous quadratic. The two-relator tests differ **if and only if f is irreducible over F_p** (nonzero, with no projective root over F_p).

To prove this, dependent coefficient pairs give identical terms. Independent pairs never give the zero matrix, because even over E the two matrices remain independent. Such a matrix has rank two or four, and the former happens exactly at f=0. If f is identically zero, both ranks are two. Otherwise, a rational root cannot occur at the degree-d ratios. Two nonrational roots occur precisely in the irreducible quadratic case. Those ratios all occur in E2, and none in E4. In E2, choosing the denominator nonzero gives p²−1 possibilities and the numerator ratio has two choices. Therefore in the separating case
```
P_(T2)−P_(T4)= 2(p²−1) p^(−4) (p^(−8)−p^(−16)).
```
Dependent R,S reduce to one relation and agree.

An explicit bank: for any nonsquare η∈F_p, impose
```
[x1,x2][x3,x4] = 1
[x1,x3][x2,x4]^η = 1.
```
Its Pfaffian is X²−ηY². This replaces four individual commuting tests by two scalar-vector commutator-product relators, with exactly the same four generators. It does not contradict the earlier four-edge minimum for individual commutation checks.

## General two-relator generator threshold: degree d versus e>d

Fix D a common multiple of d and e, and compare the corresponding two palette types. If n<2d, every independent-coefficient pencil has the same generic rank in both types. Indeed the generic rank is 2r with r≤floor(n/2)<d. A nonzero principal Pfaffian of order 2r is a homogeneous polynomial of degree r; its evaluation cannot vanish at a ratio of degree at least d. All larger Pfaffians vanish identically, so the rank equals 2r. The existence of a nonzero principal alternating minor of maximal rank follows by successive nonzero skew pivots and Schur complements, or the exterior power criterion. Dependent-coefficient ranks were already equal. Thus **no two-central-relator bank using fewer than 2d variables distinguishes the palettes**.

At n=2d take a companion C of the polynomial defining θ and the alternating pencil
```
[ 0           XI_d−YC ]
[ −(XI_d−YC)^t    0   ].
```
Its Pfaffian, up to a fixed sign, is the irreducible homogeneous degree-d polynomial of θ. Independent coefficient ratios hit a root at degree d, for example X/Y=θ, but never at degree e. At such a root the companion matrix has rank d−1, so the alternating rank drops exactly by two. Every contributing difference has the same positive sign. Hence 2d is sharp in this two-relator model. The residue of the proof is a projective-line mark: only roots in the PGL₂(F_p) orbit of θ are sampled. This matters for d≥4, when degree alone need not identify the orbit.

## Direct replay

Using nonsquares η=2,2,3 at p=3,5,7, and a companion matrix for one irreducible quadratic doubled or one irreducible quartic, enumerate all p^4 Fourier coefficient tuples and row-reduce the 16×16 block matrix. Full histograms (rank 0,8,16):
```
p       T2                T4
3       1,16,64           1,0,80
5       1,48,576          1,0,624
7       1,96,2304         1,0,2400
```
The finite computation, using irreducibility by trial division by monic polynomials to half-degree, agrees with the exact formula in every case.

This is a finite class-two group comparison and a geometric decoder via a Pfaffian of a marked pencil. It neither establishes a prime-adjacency estimate nor identifies a global arithmetic category.
