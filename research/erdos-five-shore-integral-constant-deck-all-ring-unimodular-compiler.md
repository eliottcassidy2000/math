# One integral four-card deck contains four arbitrary operators over every commutative ring

**Theorem.** There is a fully faithful direct-sum-preserving functor from four ordered endomorphisms of finite free R-modules to five ordered, pairwise complementary rank-5d direct summands of R^(10d), for *every* commutative ring R with 1. Each named four-card deletion is isomorphic to a fixed integral model depending only on d, via unimodular transformations already over the integers when the entries are integers. If multiplication by 2 on R is injective, five operators fit instead of four. In particular a single deck over Z/p^k contains at least p^(3kd²) ordered isomorphism classes for all primes and precisions. No arithmetic shtuka existence or open-problem proof is asserted.

This combines [Shannon's integral determinant-zero-defect compiler](https://github.com/eliottcassidy2000/math/commit/61cb389cff3f850aaad099525717de6dfcaa0ac4), the [binary fivefold field-lock construction](https://github.com/eliottcassidy2000/math/commit/0e4901299653f90086ca87b027188b6b38f3ea38), and the named Smith precision fork. Distinct characteristic polynomials alone do not suffice over rings; what is needed is a unit resultant.

## Integral tags

All displayed numbers are integers. Put

```
T₂=[0 1; 1 1], U₂=[1 1; -1 0],
T₃=[0 0 1; 1 0 1; 0 1 0],
U₃=[1 -1 0; 0 1 1; 1 -1 -1].
```

The determinants of (T,U,T−I,U−I,T−U) on the two tags are respectively (-1,1,-1,1,-1) and (1,-1,1,-1,1). Thus every one of the five normalized charts is complementary over every ring.

Let the five four-card operators be T, U, T⁻¹U, (T−I)⁻¹(U−I), (T⁻¹−I)⁻¹(U⁻¹−I). Write their size-two characteristic polynomials x²−a x+b and size-three characteristic polynomials x³−c x²+e x−f. Direct determinant calculation gives:

```
card       a  b  c  e  f  Res
1          1  -1  0  -1  1  -1
2          1  1  1  0  -1  1
3          -1  -1  -2  -3  -1  1
4          -1  -1  -3  -4  -1  -1
5          1  1  2  1  1  1
```

The last column is det(D₃²−aD₃+bI), the actual resultant, not merely its nonzero residue. All are ±1. The tag pair was located by exact enumeration of signed 3-square matrices with entries −1,0,1 against a finite bank of 2-square companions and signed candidates; the displayed certificates make the proof independent of the search.

## A uniform commutant lock

T₂,T₃ are cyclic over Z, hence over every R: their orbit on the first coordinate vector is the standard basis. A map commuting with a cyclic tag is a polynomial in it (with rectangular block coefficients for maps between multiple copies).

On the 3-tag the nonconstant coefficients in P+QT₃+ST₃² vanish if it commutes with U₃. Indeed the two flattened commutator columns [T₃,U₃],[T₃²,U₃] are

```
(2,-1,-1,1,-3,-2,1,2,1)
(0, 1, 2,0,-1,-2,3,-2,1).
```

Their second and third rows form a determinant −1 minor; hence Q=S=0 in every ring, without dividing by any prime. The 2-tag commutator is (-2,-2,0,2), so if 2 is a non-zero-divisor its nonconstant coefficient also vanishes. Below we avoid needing that restriction for four slots.

## Four operators, every base ring

For A₁,...,A₄∈Mat_d(R) take X=R^(3d)⊕R^(2d) and use block matrices

```
T = diag(T₃⊗I_d,T₂⊗I_d),
U = [ U₃⊗I_d   W ]
    [ 0         U₂⊗I_d ],
W = [ I   0  ]
    [ A₁  A₂ ]
    [ A₃  A₄ ].
```

The five named shores in X⊕X are the axes and graph(I), graph(T), graph(U). Their pairwise complements follow from the determinants of the tags and block triangularity.

Consider a linear map between configurations (dimensions may differ). Preserving the axes and graph(I) gives diag(G,G). The intertwiner equation for T has zero off-primary blocks because the first resultant in the table is a unit; equivalently the two Sylvester maps are invertible universally. The diagonal intertwiners are polynomials in T₃ and T₂ with rectangular base blocks. Commuting with U₃ forces the first to diag(H,H,H). The second has shape [P,Q;Q,P+Q]. The upper-right intertwining equation H W=W' G₂ on the first row gives [H,0]=[P,Q]. Thus P=H,Q=0 even in characteristic two or over a ring with 2-torsion. The next two rows give exactly HAᵢ=Aᵢ'H. Conversely every such H is plainly an intertwiner. This bijection of Hom sets preserves composition and identities, and respects the canonical direct-sum rearrangements. In particular automorphism and endomorphism algebras are recovered faithfully.

If 2 acts injectively on R, the 2-tag already forces Q=0 before the W equation. Replace the fixed top row (I,0) by (I,A₅); the other entry now carries a fifth arbitrary operator.

## Fixed integral deck: all five Sylvester maps are unimodular

Each of the five cross-ratio matrices on X is block upper triangular. Its diagonal blocks D₃⊗I_d,D₂⊗I_d are constant; its off-diagonal block depends on the input operators. The linear map Y↦D₃Y−YD₂ on 3×2 matrices has determinant equal up to sign to the resultant in the table. Therefore its integer matrix is unimodular. On 3d×2d matrices the same map is a direct sum on the d² coefficient entries and is invertible over every R. An upper unitriangular conjugation clears the entire off-diagonal block of each card. This conjugation generally differs between cards; that is the exact common-transport failure.

The ordered quartet similarity classification uses only complementarity of the first three legs, so it continues to hold over rings: normalize the axes and graph(I), then the remaining common linear map acts by similarity. Therefore the five individually normalized cards really are isomorphic over R, not merely equal in determinant, Smith spectrum, rank or reduction. All arithmetic reductions of one integral certificate are simultaneous.

For a finite nonzero ring R, each simultaneous similarity class of four input matrices has at most |GL_d(R)|≤|R|^(d²) tuples, out of |R|^(4d²). Hence this *one* deck contains at least |R|^(3d²) distinct ordered classes (strict inequality for a nontrivial finite ring). Over odd-characteristic fields the five-slot version yields at least q^(4d²). This is an exact resource-count obstruction at every prime-power precision, not only asymptotically.

## Three historical transfers

* [Integral Jordan Smith height](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/erdos_wild_jordan_integral_smith_height_20261212.md): a local rational splitting can lose integral height. Here the unit resultants prove no denominators at all are needed for the five individual splits.
* [Heisenberg tournament integral commutator Smith ladder](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/hadamard_heisenberg_tournament_commutator_integral_smith_ladder_20261212.md): retain the actual commutator lattice rather than only the mod-p rank. Our named unit minor is an all-prime lock; the 2-tag instead has a genuine factor 2 which the fixed W row repairs.
* [Ducci nine-chart integral Bézout gluing](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/gauss-cycle-155-ducci-integral-nine-chart-bezout-gluing.md): a Bézout witness turns pairwise complementarity into a uniform integral chart test. The five Sylvester unit determinants play that exact role but do not identify the five distinct clearing transports.

This isolates an algebraic source of hidden global information: every named local chart has a universally invertible certificate, but simultaneous global equivalence contains arbitrary representation-theoretic data. It is a concrete toy comparison for the absolute-shtuka and arithmetic tensor geometry program, not an actual arithmetic realization.
