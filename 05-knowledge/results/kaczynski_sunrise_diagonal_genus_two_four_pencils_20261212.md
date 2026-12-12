# Each diagonal sunrise repair is a genus-two Jacobian with exactly four trigonal elliptic directions

2026-12-12. Continue [Euler's indecomposability test](https://app.slack.com/archives/C0CR5PHT4LR/p1797049929555529) and [the explicit signed-square eigensurface](kaczynski_sunrise_eigensurfaces_product_polarizations_20261212.md). The degree-three pencils below are elliptic quotients of the genus-two curve, counted as elliptic subvarieties of its polarized Jacobian (up to isomorphism of the elliptic target and translation of the map). There is no claim that a genus-two model exists over Q.

Let E=E₀ be a non-CM sunrise chart, q:E→E₆ the cyclic isogeny of degree six, and factor q=b'a=a'b through E₂ and E₃:
```
 a:E→E₂,  a':E₃→E₆ have degree 2,
 b:E→E₃,  b':E₂→E₆ have degree 3.
```
Any sign from the signed square is absorbed in a factor. On W=E×E₆ the type-(1,3) polarization is λ°=[[3,−q^∨],[−q,3]]. Its kernel splits as C₃×D₃, where C₃=ker(b) and D₃=ker((b')^∨). The marked C₃ is rational pointwise; D₃ is its cyclotomic dual. For either nonzero isomorphism η:C₃→D₃ over K=Q(√−3), let J_η=W/Graph(η) with its descended principal polarization. It is indecomposable, and **exactly four** elliptic subvarieties have degree-three restricted polarization, represented by the charts E,E₂,E₃,E₆.

## Why there cannot be an extra elliptic pencil of degree three

Because q has squarefree degree and E is non-CM, Hom(E,E₆)=Z q. Every elliptic direction in W is the image of P↦([a]P,[m]qP) with coprime integers a,m, up to simultaneous sign. Its kernel has order gcd(a,6): from [a]P=0 and [m]qP=0, coprimality implies qP=0, and q has cyclic kernel. The induced degree on this elliptic image is
```
         3[(a−2m)²+2m²]/gcd(a,6).
```
If an elliptic subvariety in J_η has degree one or three, pull it back to the connected elliptic subvariety in W. The degree there is multiplied by either 1 or 3, according as it misses or contains Graph(η). Hence the only degrees in W to consider are one, three and nine. There are no degree-one directions. The degree-three slopes a/m are ∞,0,2,3, and the degree-nine candidates are
```
             (a,m)=(1,1),(4,1),(6,1),(3,2).
```
For the finite enumeration, choose m≥0. The inequality for degree at most nine implies 2m²≤18; m=3 would force a=6 and violate primitivity. At m=2 one has a odd and gcd(a,6)≤3, leaving only a=3. At m=1 enumerate −2≤a≤6 using the displayed formula; m=0 gives only a=1.

None of these eight directions contains a nonzero diagonal point. For the four degree-three slopes, the axes are immediate. The slope-2 direction is (a^∨R,b'R) for R∈E₂. This embedding is injective since its two kernels have coprime orders. To meet C₃×D₃ we must have R∈E₂[3]; then a^∨R∈C₃ forces R∈ker b', so the point is on the first axis. The slope-3 direction is (b^∨S,a'S) for S∈E₃; similarly S∈E₃[3] and a'S∈D₃ implies b^∨S=0 by q^∨ a'=2b^∨, so it meets only the second axis.

For the degree-nine slopes with m=1, membership in C₃×D₃ gives [6]P=0 by applying q^∨ to the second coordinate. If a=1 or 4, the 3-part of P must lie in C₃, so its q-image is zero; the second coordinate's 2-part vanishes as it is a 3-point. If a=6 the first coordinate vanishes. For (a,m)=(3,2) we have [12]P=0 from the second coordinate and [9]P=0 from the first; hence [3]P=0 and the first coordinate vanishes again. Thus no degree-nine direction contributes an extra degree-three image. A decomposable principal polarization would give a degree-one elliptic factor, also excluded. By [the genus-two gluing theorem of Frey and Kani](https://www.queensu.ca/academia/kani/sites/acadkaniwww/files/uploaded_files/Papers/FreyKani1989.pdf), the indecomposable surface is a Jacobian geometrically, and these four primitive degree-three elliptic directions give its degree-three elliptic pencils.

## Two explicit (3,3) gluings of the same surface

The orthogonal pairs on W are E with the slope-2 curve E₂, and E₆ with the slope-3 curve E₃. For the first pair use
```
         (P,R) ↦ (P+a^∨ R, b'R)   from E×E₂ to W .
```
For the second use (Z,S)↦(b^∨S,Z+a'S) from E₆×E₃. In either case the degree is three and the pulled-back form is three times the product principal polarization; these facts follow by direct substitution in λ°. Composing with W→J_η gives degree nine. Its kernel is a graph on the full 3-torsion, and the two graph formulas are particularly simple:
```
 from E₂[3] to E[3]:   R ↦ −a^∨R + η^(-1)b'R,
 from E₃[3] to E₆[3]:  S ↦ −a'S + η b^∨S.
```
Indeed b' takes E₂[3] into D₃ and b^∨ takes E₃[3] into C₃, so the formulas just solve the diagonal membership test in W. Each composite isogeny has pullback polarization three times the product and is injective on the two full elliptic factors, hence its kernel is a maximal isotropic graph and each map above is an anti-isometry for the two Weil pairings. This supplies two actual marked (3,3)-presentations, not a count inferred from the genus alone.

## The two choices do not usually descend as one unmarked surface

Assume further that the j-invariants of E,E₂,E₃,E₆ are pairwise distinct. Any polarized isomorphism between J_η and J_(−η) would have to preserve the individual E and E₂ directions, since the complete pencil census assigns a distinct j-invariant to each. On the named elliptic factors its restrictions could only be independent signs, as they are non-CM. The first graph would then need to equal the second up to sign. But −a^∨+η^(-1)b' is neither −a^∨−η^(-1)b' nor its negative on 3-torsion: a^∨ is invertible on the 3-torsion and b' is not zero there. Thus the conjugate diagonal surfaces are **geometrically nonisomorphic as ppav**. Since both are defined over K and the nontrivial automorphism of K/Q exchanges η and −η, their polarized field of moduli is exactly K. In particular they have no polarized model over Q, even though W, its form and the two axial repairs do. The generic distinct-j requirement here is genuine but holds off finitely many rational parameters: the four rational j-functions have different pole orders at T=0 (widths 2,1,6,3). The non-CM hypothesis controls the endomorphism and automorphism assertions.

This makes the difference categorical: the rational axial repairs produce product elliptic geometry, while the diagonally marked repairs produce conjugate genus-two geometry with four elliptic directions. No assertion about recovering a global integer point or a uniform height bound follows.

## No exceptions for rational T>9

[Euler removes both hypotheses in the positive rational range](https://app.slack.com/archives/C0CR5PHT4LR/p1797050142133159). In brief, a rational CM j-invariant is integral. In the formula
```
 j = I(T)^3/[T²(T−1)³(T−9)],   I=(T²−6T−3)²−48T ,
```
the monic quartic I makes any finite denominator prime of T a pole. Once T is integral, I(0)=9 and I(1)=16 force T to be a power of 3 and T−1 to be a power of 2, in the positive range. Odd exponent in T=3^m gives v₂(T−1)=1, leaving T=3; even exponent gives two positive powers of 2 differing by 2, namely 3^(m/2)−1 and 3^(m/2)+1, leaving T=9. Neither is in the range T>9. All four j-invariants are automatically distinct at a non-CM parameter: equality of any pair would compose a degree-2, -3 or -6 chart isogeny with a geometric isomorphism to give a nonsquare-degree endomorphism, impossible in Z. Thus the four-pencil and polarized field-of-moduli conclusions apply to **every rational T>9**.
