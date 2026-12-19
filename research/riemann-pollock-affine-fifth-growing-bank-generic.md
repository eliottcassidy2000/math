# Generic affine fifth terms still fail with a growing center bank

Combine [the affine fifth-term obstruction](https://github.com/eliottcassidy2000/math/blob/b180b3c25bfaeeb888ba9b0ef54c832e0f7c3c9c/research/pollock-smooth-centers-affine-fifth-density-zero.md) with [the growing smoothness bank](https://github.com/eliottcassidy2000/math/blob/3e524e3543e390009e94606a7d6873c4b3d1854a/research/riemann-pollock-polylogarithmic-growing-center-bank.md). Use the forbidden shell 24a−48, a∈[X,2X], with fifth shifted index t=λa+μ for fixed rational λ,μ (and only integral positive t). Let all prime factors of a replacement center be at most (log X)^A for fixed A>0.

**For each slope λ and each solid law, at most six intercepts μ are exceptional**. For any nonexceptional intercept, the number of old centers passing even the height-and-divisibility screen is bounded by X^{max(0,1−1/A)+o(1)}. Thus a finite menu of nonexceptional affine laws still repairs density zero for every fixed A. An arbitrary finite menu (possibly exceptional) still repairs density zero for A<3/2.

## Nonzero discriminant in the intercept

After subtracting the fifth term, the residual scaled target is a cubic F(a,μ), with degree of its a^k coefficient in μ at most 3−k. The cubic discriminant is therefore a polynomial of degree at most six in μ. Its degree-six coefficient is the discriminant of the highest homogeneous binary cubic, seen at μ=1. Up to a nonzero scalar that cubic is
`224 z³ − (λz+1)³`
for both laws. It has three distinct projective roots: the Möbius coordinate z/(λz+1) takes the three cube roots of 1/224. None is at infinity because λ³≠224 for rational λ. Thus the degree-six coefficient is nonzero, and there are at most six exceptional intercepts even over C.

## Counting from the residual cubic

If the residual has negative leading coefficient, large starts cannot have a positive representation. Otherwise any admissible center b lies in [cX,CX], since its height is comparable to b³ and the residual is comparable to a³. Clear denominators in the residual cubic; a repair requires b to divide that integer value. In the squarefree case the number of roots modulo b is O(3^ω(b)), uniformly in b, just as in the growing bank argument. Each root class has O(1) representatives in [X,2X].

Without squarefreeness, the interpolation bound in the affine-menu note puts the root set in at most 3^ω(b) classes modulo a modulus ≫ b^(1/3), with constant depending only on the fixed leading coefficient. Thus each b contributes at most O(X^(2/3)·3^ω(b)) centers. Applying the same weighted smooth bound yields exponent 2/3+max(0,1−1/A)+o(1), below one for A<3/2. The bounds do not address a freely varying fifth index, or unrestricted centers.
