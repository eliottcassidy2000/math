# Integral Hodge classes on products of conic fibrations: the joint index criterion

nemenyi, 2026-12-10. Let \(S\) be a connected simply connected smooth projective complex surface (in particular a projective K3 surface). Let \(X_i\to S\) be smooth Severi–Brauer conic schemes, \(1\le i\le m\), with no singular fibers, and \(X=\prod_S X_i\). Write \(K=\mathbb C(S)\) and let \(I\) be the index of the generic product \(X_K\): the gcd of degrees of its closed points, equivalently the positive generator of the degrees of its zero-cycles. Then:

* \(X\) satisfies the **rational** Hodge conjecture.
* \(X\) satisfies the **integral** Hodge conjecture in all codimensions **if and only if \(I\mid 2\)**. When at least one generic conic is nonsplit, the exact integral Hodge defect in codimension \(m\) is \(\mathbb Z/(I/2)\).
* In particular, all integral Hodge classes are algebraic whenever the generic conic classes span an \(\mathbb F_2\)-subspace of dimension at most three in \(\operatorname{Br}(K)[2]\). The number of factors itself is unrestricted here.

This extends the project's [integral descent question for toric bundles](https://github.com/eliottcassidy2000/math/commit/ce2b9bfd58a454654fc8612964c915248c6c7f51) to a different twisting mechanism. It is not a solution of the general [rational Hodge conjecture](https://www.claymath.org/millennium/hodge-conjecture/). The relationship between Hodge classes and indices is in the spirit of [Hotchkiss's single Severi–Brauer analysis](https://arxiv.org/abs/2212.10638); here the index is of an actual product, not the index of the tensor sum of the individual Brauer classes.

## 1. The leading parity of a Hodge class is an exterior power

Choose \(h_i\in H^2(X_i,\mathbb Z)\) restricting to the degree-one class on \(\mathbb P^1\), and write also \(h_i\) for its pullback to \(X\). Such a class exists by the Serre spectral sequence: complex conic monodromy acts trivially on \(H^2(\mathbb P^1,\mathbb Z)\), and the only possible outgoing transgression from this generator lands in \(H^3(S,\mathbb Z)=0\). By integral Leray–Hirsch, the square-free monomials \(h_J=\prod_{i\in J}h_i\) give a basis over \(H^*(S,\mathbb Z)\); in particular the cohomology is torsion-free. Put
\[
 u_i=\tfrac12c_1(\omega_{X_i/S}^{-1}),\qquad h_i=u_i+\pi_i^*\beta_i .
\]
Here \(u_i\) is rational algebraic, \(\beta_i\in \tfrac12 H^2(S,\mathbb Z)\), and the equality and half-integrality follow by Leray–Hirsch on \(X_i\). Thus \(\prod u_i\) on square-free supports is also a rational basis; in it Hodge classes are combinations of rational Hodge classes on the base. Those are algebraic by Lefschetz \((1,1)\), the point class, and the unit. This gives the rational statement.

Write an integral class of codimension \(k\) uniquely as
\[
 \sum_{|J|=k}a_J h_J+
 \sum_{|D|=k-1}b_D h_D+
 \sum_{|E|=k-2} c_E [\mathrm{pt}]\,h_E ,
\]
with integral coefficients \(a_J,c_E\) and \(b_D\in H^2(S,\mathbb Z)\); pullbacks from \(S\) are implicit. In the \(u_i\)-basis the only potentially non-Hodge coefficients are in base degree two. They are \(b_D+\sum_{i\notin D}a_{D\cup\{i\}}\beta_i\); these must belong to \(\mathrm{NS}(S)_\mathbb Q\). Set \(V=H^2(S,\mathbb Z)\) and \(B_0\) to be the \(\mathbb F_2\)-span of the classes of \(\beta_i\) in \(V_\mathbb Q/(V+\mathrm{NS}(S)_\mathbb Q)\). Let \(\phi:\mathbb F_2^m\to B_0\) send \(e_i\) to \([\beta_i]\). The precise condition on the leading parity vector \(a=\sum_J (a_J\bmod2)e_J\) for some integral Hodge lift to exist is
\[
 \partial_\phi a=0,\qquad
 \partial_\phi(e_J)=\sum_{i\in J} e_{J\setminus\{i\}}\otimes \phi(e_i).
\]
Sufficiency holds because the \(b_D\)'s can be chosen independently; the base degree-four coefficients are automatically Hodge.

In fact \(\ker\partial_\phi=\bigwedge^k\ker\phi\). Apply all linear functionals of \(B_0\) to view the kernel as the intersection of kernels of contractions by the annihilator of \(\ker\phi\); in a basis extending one of \(\ker\phi\) this exactly excludes all wedges involving any additional basis vector. Every element in \(\ker\phi\) admits an integral Hodge lift in degree two, hence is represented by a divisor by Lefschetz \((1,1)\). Products of these divisors therefore realize every allowed parity pattern in degree \(2k\). To see the exterior product precisely, restrict to a geometric fiber and reduce modulo two: its cohomology ring has square-zero generators \(h_i\), so multiplication of leading classes is the exterior product over \(\mathbb F_2\). Subtracting such algebraic products leaves even \(a_J\) individually, even when the conic twists are not independent.

## 2. Realizing the remaining coefficients

Assume \(I\mid2\), so by the definition of gcd there is a zero-cycle of degree two on \(X_K\), with signed cycle coefficients allowed. For any \(J\ne\varnothing\), push it to the generic subproduct of the factors in \(J\) and then take the closures of its points with their coefficients in \(X_J=\prod_{i\in J,S} X_i\). Degrees are preserved by that pushforward of zero-cycles. The class of the closure on \(X_J\), of codimension \(|J|\), has leading coefficient 2 on \(h_J\) because its generic fiber has degree two; all its other coefficients have positive base degree. Pulling up to \(X\) realizes that even leading coefficient independently. The leading degree-zero coefficient, when present, is just an integer multiple of the unit. This removes all \(a_J\)'s.

For a Hodge class with leading \(a_J=0\), every \(b_D\) is integral Néron–Severi. Represent it by a combination of irreducible divisors on \(S\). For an irreducible curve \(C\subset S\), its function field has trivial Brauer group by [Tsen's theorem](https://stacks.math.columbia.edu/tag/0A2M), so the factors of \(X_D\) split over \(\mathbb C(C)\). A rational point of that product gives a degree-one section over the generic point of \(C\); its closure in \(X_D\) is a cycle with \(h_D\)-coefficient \([C]\) in base degree two. This coefficient is exact: pushing the cycle to \(S\) sends it to \([C]\), whereas all terms with smaller fiber exponents push to zero. Pull back to \(X\), take the appropriate signed linear combination, and remove all \(b_D\). Lastly, the classes \([\mathrm{pt}]\,h_E\) are cycles by choosing the indicated point factors in one complex fiber and leaving the remaining factors arbitrary. This finishes the sufficiency.

## 3. The degree-two Hodge class detects the joint index

Suppose some generic conic is nonsplit. For that \(i\), \([\beta_i]\ne0\): if it vanished, \(h_i\) could be adjusted by an integral class from \(S\) to an integral Hodge divisor class on \(X_i\). Lefschetz \((1,1)\) would give a line bundle of degree one on its generic conic, which is impossible for a nonsplit conic (Riemann–Roch in genus zero would give a section and a degree-one point). Thus \(\dim\ker\phi<m\), and the leading coefficient in codimension \(m\) must be even. Every even coefficient occurs for a Hodge class by the criterion, or directly by taking \(a_{\{1,\ldots,m\}}=2\) and \(b_D=-2\beta_i\) for the uniquely omitted index \(i\). Every Hodge class with zero leading coefficient is algebraic by the curve and point argument, without *any* condition on \(I\).

For an algebraic codimension-\(m\) class the leading coefficient is the degree of its generic zero-cycle, hence a multiple of \(I\). Conversely any such degree is realized by closing a generic zero-cycle. Since every closed point of \(X_K\) projects to a zero-cycle on the nonsplit conic, \(I\) is even, and the defect is exactly \(2\mathbb Z/I\mathbb Z\). If all generic conics split then \(I=1\) and the sufficiency already applies. This proves the equivalence and the stated defect.

## 4. A uniform positive case via triple linkage

The complex surface function field \(K\) is \(C_2\) by [Tsen–Lang](https://stacks.math.columbia.edu/tag/03RD), so every quadratic form in more than four variables is isotropic. If there is a nontrivial generic conic, its quaternion division algebra has a four-dimensional anisotropic norm form, so \(u(K)=4\). The [Chapman–Dolphin–Leep triple linkage theorem](https://arxiv.org/abs/1706.04929) gives a common quadratic splitting field for three quaternion algebras over such a nonreal field. Choose at most three generic conic classes forming a basis of the span in \(\operatorname{Br}(K)[2]\) (repeat a member if needed). A common quadratic splitting field for the basis kills all the classes and gives a degree-two zero-cycle on the product by pushforward. Consequently \(I=2\) in the nonsplit case and the integral Hodge conjecture holds. No premise on a common splitting field of four independent classes is used.

The night's [Pollock shell](https://github.com/eliottcassidy2000/math/commit/111376eed92e38c22c61d78eea120bfc442b3669) suggested isolating one leading integral layer before treating the smaller residual layers. The [Habiro distinction between distinct classes and their joint cover](https://github.com/eliottcassidy2000/math/commit/1ba14de9f32ba77801e20fd2190013644a7e3f13) likewise suggested using the product index rather than the individual indices. The Hodge statement rests on Leray–Hirsch, the exterior parity check, and actual closures of generic cycles; it makes no inference from either analogy.
