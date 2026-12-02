# Planar Jacobian: what three collision pairs can hide

This extends the [three-pair floor](../planar_jacobian_generic_line_three_pairs_20261202/README.md) for a complex planar polynomial map F with nonzero constant Jacobian. It separates two structures with the same count: three unrelated pairs and three edges of a single triple. The argument makes no assertion that a planar counterexample exists.

**Results.** On a generic line, a target value hit exactly r≥3 times cannot be the only target value with that multiplicity. In particular, if the generic collision count is 3, 4 or 5, all the collisions are ordinary nodes; no three preimages belong to the same target value. Independently, on a generic parallel pencil, each geometric component of the **ordered collinear triple cover** has degree at least four over the intercept. At degree three the collision-gap unit equation would force a specific elliptic curve, and the exact area identity eliminates it.

## 1. Marked fibres versus a count

Write the generic line as y=sx+b, and a collision configuration as distinct horizontal coordinates x_i on it with the same F-value. We use three results from the earlier notes:

1. At finite b and generic s, a pair gap cannot vanish. Any escaping pair must be the unique possible quadratic inertia partner towards source direction s. In particular a collinear collision of three or more points cannot escape at finite b: if one endpoint diverges, the leading horizontal term of one coordinate of F forces every endpoint to diverge, but there is at most one other point with the same generic direction and target value in the completed field.
2. At b=∞, each x_i grows at most as fast as b. Faster growth would force a second endpoint to grow faster too, and the two generic-direction inertia partners have finite intercept, a contradiction.
3. For every marked pair, (x_j−x_i)db is exact on the fixed pencil; this follows by restricting the [moving area form](../planar_jacobian_moving_line_gap_factors_20261202/README.md), and is preserved by passage to a finite cover. A gap cannot be independent of b even after algebraic extension in s, by the midpoint argument in the three-pair-floor note.

Accordingly on the normalized fixed-pencil component of a marked triple, x_i and all differences are regular over every finite b, and all three differences are units there. These are claims about places after compactifying, so they apply also at finite intercepts not in the initial étale chart.

For the first result, assume there is exactly one F-value with r distinct preimages on a generic line, for some fixed r≥3. Separability makes their unordered x-coordinate set rational over C(s,b), so the polynomial with those r roots has coefficients in C(s,b). Set k to an algebraic closure of C(s). By the finite-intercept assertion its coefficients are in k[b] and its discriminant is a nonzero constant in k. The root cover is finite étale over the affine b-line. Such a cover over k is trivial: a connected component of degree d ramifies only over infinity, where the ramification contribution is at most d−1, so Riemann–Hurwitz forces d=1. Each x_i therefore lies in k[b]. Every difference of two such polynomials is a unit in k[b], hence is independent of b. This contradicts item 3. The same proof prohibits any rational unordered r-set of colliding points, not just one singled out by multiplicity.

Each generic line has finitely many collisions (the earlier normalization lemma). On the line space the ordered pair incidence is generically étale, because its components are generically finite and separable over that space. At a pair this means the two tangent vectors DF(p)(1,s) and DF(q)(1,s) are linearly independent: they are the two columns, up to sign, of the derivative of the pair equations in the two endpoint coordinates at fixed (s,b). Thus the image curve of a generic line has only ordinary multiple points in the affine plane, with transverse smooth branches. An r-fold point contributes exactly \(\binom r2\) unordered pairs. The multiplicity result shows that an r-fold point with r≥3 uses at least \(2\binom r2\) pairs across all points of that multiplicity. By the three-pair floor, 3 is the first remaining count; counts 3, 4 and 5 all have only nodes. In the minimal case the three pairs therefore form a matching on six distinct source points. A triangle of colliding pairs would have the same raw count, but is forbidden.

## 2. A moving ratio obeys a unit equation

For a geometric ordered triple component over k(b), put
\[
 x=x_1,\qquad \delta=x_2-x_1,\qquad z=(x_3-x_1)/\delta .
\]
Choose a finite algebraic extension in s when differentiating on any geometric component. The coordinate derivatives extend uniquely through the separable function field. Since all three endpoints share the same F-value, the pulled-back area forms \(dx_i\wedge dy_i\) are equal: this is exactly where the common nonzero Jacobian is used. As \(y_i=sx_i+b\), the three quantities \((x_i)_s-x_i(x_i)_b\) coincide. Subtracting the first from the second and third gives
\[
 z_s-(x+z\delta)z_b=z(z-1)\delta_b.
\]
In particular if \(z_b=0\), the right side forces \(\delta_b\) to lie in k. Hence \(\delta=a b+d\) with \(a,d\in k\). If a is nonzero this has a forbidden finite zero, and otherwise the gap is independent of b. Thus z is nonconstant on every geometric ordered triple component.

Both z and \(1-z\) are units over finite b. Equivalently the ordered marking gives a nonconstant morphism from the punctured pencil curve to \(\mathbb P^1\setminus\{0,1,\infty\}\). This is the function-field abc pattern, with \(z+(1-z)=1\). More precisely, writing g for the genus of the smooth compactification and S for the number of points over b=∞, Riemann–Hurwitz yields \(\deg z\le 2g+S-2\). Each point over 0, 1 or ∞ adds its ramification defect, and there are at most S such points in total. In particular \(S\ge3\) and the intercept map has degree at least three.

## 3. Degree three forces an elliptic period

Suppose the degree of b on this ordered component is exactly three. Then there are precisely three punctures, each a simple pole of b. Every gap \(\delta_{ij}=x_j-x_i\) has poles of order at most one there by the growth bound. It has no finite zero or pole. It cannot have a simple zero at any puncture: the pole of b is simple, so a simple zero of the gap gives a nonzero residue of \(\delta_{ij}db\), contradicting exactness. Every gap is nonconstant and therefore has a zero. Its only possible divisor has one double zero and simple poles at the other two punctures.

The three gaps \(\delta_{12},\delta_{13},\delta_{23}\) have distinct double-zero punctures. Indeed if any two share a zero, their divisors agree, so their ratio is constant, and \(\delta_{13}=\delta_{12}+\delta_{23}\) would give constant z. Denote their zero punctures by C, A, B respectively. Then z has divisor \(3A-3C\), \(z-1\) has divisor \(3B-3C\), and \(\delta_{12}^3z(z-1)\) is a nonzero constant. Choose a scalar \(\gamma\) so that \(Y=\gamma/\delta_{12}\) satisfies
\[
 Y^3=z(z-1).
\]
This cubic is irreducible over k(z) by its order-one zero at z=0. As the map z has degree three, it generates the whole curve together with Y. The smooth projective model is the smooth plane cubic \(Y^3=Z(Z-W)W\); it has genus one. The three punctures are the totally ramified points over \(0,1,\infty\) and give differences of order three in the elliptic group law. This is not an assumed analogy with torsion: the divisors of z and \(z-1\) force the relations.

By Riemann–Roch on the cubic, the space of functions with at most simple poles at \(A+B+C\) has dimension three, with basis \(1,1/Y,z/Y\). Consequently
\[
 b=b_0+(a+d z)/Y,\qquad d\ne0
\]
because b has a pole at C. But
\[
 \frac{db}{Y}
   =\frac12\,d_{\mathrm{diff}}\!\left(\frac{a+d z}{Y^2}\right)
      +\frac{d}{2}\,\frac{dz}{Y^2}.
\]
Here \(d_{\mathrm{diff}}\) denotes exterior differentiation on the fixed pencil, to distinguish it from the scalar d. The one-form \(dz/Y^2\) is holomorphic and nonzero: at A and B, \(z\) or \(z-1\) has order three and Y has a simple zero; at C, z has pole order three and Y pole order two. A nonzero holomorphic 1-form on a smooth projective curve is not exact as a meromorphic differential, since the derivative of a rational function with a pole would itself have a pole. Thus \(db/Y\), proportional to \(\delta_{12}db\), is not exact. This contradiction puts the ordered triple intercept degree at least four.

## 4. Where to use this

* **Keep the collision partition alongside the count.** At count 3, do not search for a cubic model of three mutually colliding points: search for three disjoint node pairs. This is the precise analogue of retaining which objects lie in the same fibre before projecting to a metagraph count. Compare the [two tournament nines](../tournament_torsion_equivariance_20261201/README.md): the raw weight agrees, while an additional marked-fibre test splits the two structures. Here the distinguishing test is shared endpoint incidence, and the candidate with all three edges on one triple is excluded by a field-theoretic obstruction. Neither spectrum is deduced from the other.
* **A monodromy lever.** If the action on the points of a generic target fibre is doubly transitive and a generic source line has a group of r≥3 mutually colliding points, all generic target-fibre pairs have the same number r of fibre points on their line. The reason is that this number is invariant under monodromy, and geometric incidence is algebraic over the target function field. So all generic line collisions then come in r-fold groups, not a mix of nodes and triples. The multiplicity argument gives a lower bound \(2\binom r2\) in that case. Generic pairs on any full collision component project dominantly to the target, so omissions over nongeneric target values do not affect the statement.
* **Next proof target.** Three nodes have no shared endpoint, so the unit equation above does not apply directly. The next test is to put the three signed gap forms on a common cover and retain the three midpoint labels together with the norm and trace bounds. Any candidate use of a triple must first pass the degree-four marked-cover gate.
