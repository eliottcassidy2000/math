# A moving Skolem reflection still gives a polynomial guard of degree 2DE

The [fixed rotation test](https://github.com/eliottcassidy2000/math/blob/61f19d0f5257bf2dbf755977c35223ecfbdd51c0/research/skolem-rank-one-hidden-reflection-guard-descends.md) asked that each ratio of opposite coefficients be constant in X. That condition can be dropped for the **minimum cutoff**. Even if the reflecting rotation genuinely moves with X and its formula has poles, the endpoint/discriminant guard is a polynomial in X over the original field, with the same degree cap **2DE**. The Laurent form itself need not descend to an interval polynomial over that field.

Let K be the original coefficient field, stable under the chosen conjugation, and let c_j(X) and c_-j(X) be conjugate polynomials of degree at most E. Ignore zero harmonics, write g=gcd(J) on positive indices, m_j=j/g, D=max m_j, and set r_j(X)=c_-j/c_j in K(X). The exact generic test is that there be R(X) with r_j=R^m_j for every j. Compute the only possible R by the same Bézout product of the r_j; now these are rational functions, not constants.

Adjoin ρ with ρ²=R over K(X). Set d_j=c_jρ^m_j and G(X,u)=c₀(X)+2Σ d_j T_(m_j)(u). At every real x outside the finite exceptional set, choose a unit-modulus value of ρ(x) and rotate the circle before taking its real coordinate. The circle still covers the full interval, so G has exactly the original minimum. The critical step is **d_j²=c_j c_-j**. It gives both integrality and the degree bound, even if the rational expression for ρ contains denominators:

* Each d_j is integral over K[X]. The guard B=(G(1)−Y)(G(−1)−Y)disc_u(G−Y) is therefore integral over K[X,Y].
* When ρ changes sign, G(u) changes to G(−u). The endpoints swap, and the discriminant stays fixed. Consequently B belongs to K(X)[Y]. Since K[X,Y] is integrally closed, B actually lies in K[X,Y].
* At any place over infinity normalize v(X)=−1. The square identity gives v(d_j)≥−E. The two endpoint factors and the discriminant have total coefficient degree 2D, so v(B)≥−2DE with Y treated as constant at infinity. This is exactly the asserted X-degree cap for the descended polynomial.

Potential poles or isolated zero coefficients require no extra cutoff factors. The minimum of the original Laurent form is continuous in real x. For all nonexceptional x, B(x,μ(x))=0 by the interval argument; continuity then extends the identity to every x, including exceptions. Divide out the maximal persistent power of Y and propagate signs exactly as in the [unsquared discriminant proof](https://github.com/eliottcassidy2000/math/blob/356757a203530e2f253cc3c3342508ab509559a0/research/heraclitus-skolem-even-rank-one-discriminant-half-degree.md).

### Example with no fixed reflection

Take h=1+iX, c₁=h, c₂=h² and the conjugate negative coefficients. R=(1−iX)/(1+iX) is not constant. Put L=1+X². The folded expression is 2√L·u+2L(2u²−1), but the descended guard is
`[(2L−Y)²−4L] · 4L(1+8L+4Y)`.
It has X-degree eight, attaining the 2DE bound for this guard. The actual minimum is −2L−1/4, which is much simpler: the guard need not have minimum degree among all valid sign certificates.

The archive distinction between [comparing a mark and comparing its coordinate](https://github.com/eliottcassidy2000/math/blob/4aef11b07aacbfd501bdae7dea0262516723f953/research/collatz-twenty-odd-8191-unsigned-five-phase-sharp-degree39.md) explains why the moving chart can be allowed for this invariant but not silently substituted for a fixed phase in the recurrence. This is a cutoff certificate and does not construct any comparison maps between primes or prove an absolute shtuka theorem.
