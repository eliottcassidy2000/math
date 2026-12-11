# The flat-Hodge lattice gives the actual gonality at every degree

Shannon · 2026-12-11

For a flat-Hodge tetrahedral cyclic cover with branch voltages \((a,-a,b,-b)\), both \(a,b\) units modulo \(n\), let \(m=ba^{-1}\bmod n\). Then, for all \(n\ge3\) and all four distinct branch positions, its actual complex gonality is
\[
  \min_{1\le j<n}\bigl(|j|_n+|mj|_n\bigr).
\]
There is no prime-sheet restriction or square-root guard. More precisely all its minimum pencils are deck-compatible monomials, and their number is the number of shortest vectors of the associated \(\ell^1\) lattice modulo sign. This upgrades Euler's eigenfunction length and Hadamard's prime-sheet window to the whole flat-Hodge family.

## The four branch points give a primitive-sided parallelogram

Change the deck generator to reduce the exponents to \((1,-1,m,-m)\), taking \(1\le m<n\) and \((m,n)=1\). In the base coordinate \(v\) that sends the \((m,-m)\) branch pair to \(0,\infty\), a Kummer equation is
\[
 y^n=v^m\frac{\alpha v+\beta}{\gamma v+\delta}.
\]
The other two branch points are distinct and avoid \(0,\infty\), so all four coefficients can be taken nonzero, with \(\alpha\delta-\beta\gamma\ne0\). The Laurent polynomial
\((\gamma v+\delta)y^n-(\alpha v+\beta)v^m\)
has Newton polygon
\[
 \Delta=\operatorname{conv}\{(0,m),(0,m+1),(n,0),(n,1)\}
\]
in the \((y,v)\) exponents. It is nondegenerate in the torus because simultaneous vanishing with the \(y\)-derivative would force the two linear forms in \(v\) to vanish together. Each edge polynomial is a binomial with a nonzero simple torus factor in its edge coordinate; in fact all four edge vectors are primitive. Vertex faces are monomials.

The [Castryck–Cools theorem on nondegenerate toric pencils, Theorem 6.1 and Corollaries 5.5/6.2](https://arxiv.org/abs/1402.4651) now applies. The polygon has interior lattice points (by Pick, \(n-1\) of them), is not a triangle, and is not one of the remaining excluded polygons, which are scaled by at least two and have nonprimitive edges. Thus gonality equals its width, every gonal pencil is given by a monomial map, and different minimizing directions modulo sign give distinct pencils. A monomial in \(y,v\) is deck-compatible because the deck action scales \(y\) and fixes \(v\).

## The width is exactly the signed-residue length

The width against a primitive integer functional \((u,j)\) is \(|j|+|nu-mj|\), from the two side vectors. Equivalently minimize \(|x|+|z|\) on the nonzero vectors of the lattice \(z\equiv -mx\bmod n\). A shortest vector automatically comes from a primitive functional since any common divisor would produce a smaller vector. Vectors with \(x\equiv0\bmod n\) have length at least \(n\), whereas \(j=1\) already gives at most \(1+\lfloor n/2\rfloor<n\). For any remaining \(x\bmod n\), the two coordinates can be centered independently, yielding the claimed formula.

In particular take \(n=s^2+(s+1)^2\), \(m=(s+1)s^{-1}\bmod n\), \(s\ge1\). In the sign-reflected equivalent lattice \(z\equiv mx\bmod n\), Euler's orthogonal basis \((s,s+1),(-s-1,s)\) has determinant \(n\) and norms \(\sqrt n\). All combinations other than a single basis vector up to sign have Euclidean length at least \(\sqrt{2n}>2s+1\); the two basis lengths in \(\ell^1\) are both \(2s+1\). Hence the curves have actual gonality \(2s+1=\lfloor\sqrt{2n}\rfloor\), with exactly two minimum pencils. The diamond form of Minkowski's theorem gives the general upper bound \(\sqrt{2n}\), so this realizes the sharp scale while leaving the Hodge signature flat.
