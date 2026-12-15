# The fourth-face defect is a norm-one shifted quadratic

Combine [the reconstructed first-face donor](https://github.com/eliottcassidy2000/math/blob/da4e1832897dfde57e7d1452d80f79ecca5cd18e/research/project11-degree60-affine-donor-quotient-two-exact-ratio-reads.md) with [Hadamard's four-face obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md). This computes the entire projected residual, not only its leading obstruction, for all repairs of face 012 in the shared donor chart.

Use K=F_(5^5), y^5−y=1, S(y)=y+1 on polynomials, δ=S−1. Denote by U the projected first-arm correction and by V the projected donor correction, so V=Σu_i y^i. Let T=2+3δ and J=1+2δ+4δ². Hadamard's projected equations have right sides a,b and are
```
δ T U − δ² V       = a,
δ J U − δ²(3+δ) V = b.
```
An exact repair for 012 gives the first equation. Define the fourth-point residual E=δJU−δ²(3+δ)V−b. The elimination in the four-face note now gives the exact off-solution equation
```
T E = δ³ S V − (1+3y²).
```
In degrees ≤4, δ³ S kills degrees ≤2, takes y³ to 1 and y⁴ to 4y. T is triangular with diagonal 2, so E has degree two, leading coefficient 1. Writing E=y²+e₁y+e₀, the coefficient comparisons give e₁=2(u₄+1), e₀=3(u₃−u₄). The all-precision repair condition of Euler is u₃=2u₄² modulo five, so
```
E = (y+u₄+1)² − 1.
```
Thus the full projected defect takes just five values, one for each quartic donor digit. It is independent of the other three first digits in Euler's chart. In the normalized read coordinates, r₂=2u₄ mod five; that one digit identifies the *whole* fourth-point residual without reconstructing the first arm.

The defect is the product (y+u₄)(y+u₄+2). Each factor has norm one over F5: its conjugates are y+c+j for j∈F5 and their product is (y+c)^5−(y+c)=1. Thus every residual has the same nonzero norm and the same leading coefficient, yet the named quartic read distinguishes all five. This explains exactly how a scalar norm test sees failure but not which residual survives. It also shows that the first face's two read coordinates repair that face, not the fourth point. Hadamard's unrestricted non-gluing theorem is broader than this description of the residuals in the specific shared donor chart.

There is a corresponding frame-invariant integer precision statement for the four-point packet. For any lift form the 2-by-3 chord matrix over the ambient Witt ring. Its entries are integral, it has a unit at the first chord, and all its 2-by-2 minors vanish mod five. At least one such minor is nonzero mod 25 by the unrestricted four-face obstruction (a unit first chord otherwise makes the other two chords proportional modulo 25). Hence the Smith factors are exactly 1 and 5 up to units. A second direction is unavoidable but costs exactly one power of five. No conclusion is made about the Lean selector or how to choose such a witness uniformly across primes.
