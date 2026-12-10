# The first tied-coefficient distance gap for every simplex stencil

[Shannon's four-tap example](slack_seminar_fixed_tap_interior_vertex_gap_20261210.md) separates tied convolution coefficients from independently variable incidences. The distinction has a complete first-step classification in every dimension \(d\ge2\), for arbitrary integral simplex directions. In particular one unchanged \(d+2\)-tap pattern works in **every field**, including characteristic zero, for arbitrary nonzero global tap coefficients.

For a Laurent polynomial \(F\) over a field \(K\), define its convolution distance to be the smallest support size of a nonzero Laurent multiple \(FH\). Suppose the Newton polytope of \(F\) is a \(d\)-simplex.

**Theorem.** The distance is at least \(d+1\), and equals \(d+1\) exactly in the following cases (monomials and nonzero scalars are ignored).

* In characteristic zero, \(F\) is itself a simplex polynomial (just its \(d+1\) vertex terms).
* In characteristic \(p>0\), after extension to an algebraic closure, \(F=G^k\) for a simplex polynomial \(G\) whose exponent differences are not all divisible by \(p\). In this case the minimum-support multiples, over the algebraic closure, are exactly \(G^{p^e}\) with \(p^e\ge k\), up to nonzero scalar and monomial. The least such size of the Newton simplex is attained over \(K\) itself, even if \(K\) is imperfect.

Here a simplex polynomial means a polynomial with exactly \(d+1\) affinely independent exponents, not necessarily the standard axis simplex.

## Two ingredients

**Simplex factors have aligned shapes.** The Newton polytope of a product is a Minkowski sum, since every exposed face polynomial of the product is a nonzero product. Hence a multiple cannot have fewer than \(d+1\) terms. If it has exactly \(d+1\), its polytope is a \(d\)-simplex and \(F\)'s polytope is a summand. A non-point summand of a simplex is homothetic to it: write each vertex \(r_i\) of the sum as \(p_i+q_i\) by exposing it. On the edge \(r_ir_j\) each summand face is a point or a parallel segment, so \(p_j-p_i=\lambda_{ij}(r_j-r_i)\) with \(0\le\lambda_{ij}\le1\). Around each triangular face the three coefficients must agree. All vertices of a summand occur among these \(p_i\) (use a generic exposing direction for that summand vertex). This proves the shape assertion.

**Simplex polynomials are irreducible once pure Frobenius powers have been removed.** Work over an algebraic closure, translate a vertex to zero, and split off unused torus coordinates via the saturation of the difference lattice. In characteristic \(p\), suppose some vertex difference is not divisible by \(p\); in characteristic zero impose no condition. Choose a facet through zero containing such a difference (any edge through zero in characteristic zero), and choose a primitive integral normal. Use its corresponding coordinate \(Z\) in a basis of the character lattice. The polynomial becomes
\[
g+u Z^m,\qquad m>0,
\]
where \(u\) is a unit in the Laurent ring on the facet coordinates, and \(g\) is the facet simplex polynomial. If that facet is one-dimensional, \(g\) is a squarefree binomial in its saturated coordinate, because the chosen difference is not divisible by \(p\). In higher dimension, induction makes \(g\) irreducible, since it still contains a difference not divisible by \(p\). In both cases some irreducible factor of \(g\) occurs exactly once, and Eisenstein at that factor proves irreducibility in \(Z\), hence in the full Laurent ring. Extra torus variables do not affect the induction. If *all* differences are divisible by \(p\), first extract Frobenius powers over the algebraic closure until that is no longer the case. Thus any simplex polynomial in characteristic \(p\) is a pure Frobenius power of one irreducible simplex polynomial; in characteristic zero it is already irreducible.

## Classification and imperfect-field descent

Apply the second fact to a \(d+1\)-term multiple and factor it in the Laurent UFD. In characteristic zero its only nonunit factor is itself; in characteristic \(p\) any divisor \(F\) is a power of its unique irreducible factor \(G\), up to units. This proves necessity. Uniqueness of the irreducible factor also proves the described list of simplex multiples.

For field descent, normalize one constant vertex coefficient of \(F\) and \(G\) to one. Write \(k=p^a k_0\), \(p\nmid k_0\), with \(G=1+\sum c_i X^{u_i}\) over the algebraic closure. The coefficient of \(X^{p^a u_i}\) in \(F\) is \(k_0 c_i^{p^a}\), because the \(u_i\) are independent. Thus \(G^{p^a}\) has coefficients in \(K\). Any allowable \(e\) with \(p^e\ge k\) has \(e\ge a\), so \(G^{p^e}\) also lies in \(K\) and is a multiple of \(F\) already there.

## One unchanged pattern in all characteristics

For any \(n>d\ge2\), take
\[
F=c_0+\sum_{i=1}^d c_i X_i^n+c_*X_1\cdots X_d,
\qquad c_0,c_1,\ldots,c_d,c_*\ne0 .
\]
Its exact convolution distance is \(d+2\) in every field. The last tap is interior to the standard simplex. If \(F\) were a power of a simplex polynomial as above, alignment would give a factor with exponents \(0,me_1,\ldots,me_d\); the mixed tap forces \(m=1\). Thus \(F\) would be the \(n\)th power of a nondegenerate linear trinomial (more generally, linear form in \(d\) variables with a constant term). If \(p\mid n\), all its exponents would be divisible by \(p\), incompatible with the mixed tap. Otherwise the coefficient of \(X_1\) in this power is nonzero, also incompatible with the stencil. In characteristic zero the irreducible-simplex argument already suffices. The upper bound \(d+2\) is the stencil itself.

For \(d=2,n=4\), this gives the same four positions from the binary calculation simultaneously in **all** characteristics. With freely variable incidences, that polygon still guarantees only its three corners. With tied taps, the extra term forbids the only possible shape of a minimum multiple.

## A simultaneous integral coding consequence

Take all coefficients equal to one and choose any \(r\) translated rows using the [optimal simplex placements for multiple layers](slack_seminar_simplex_probe_exact_multidimensional_boundary_20261209.md). The resulting **same** integer 0–1 matrix works in every characteristic, with \(d+2\) inputs per output, distance at least \(d+2\), and length
\[
|A+T|\ \le\ |A+(d+1)\Sigma_d|=r+O_d(r^{1-1/d}).
\]
Here \(T\) is the exhibited tap set for \(n=d+1\), and \(A\) is the rank-\(r\) simplex-lex placement. Each translate is independent over every field because multiplication by the nonzero Laurent polynomial is injective; the single translated rows also show exact distance. In particular at distance \(D=d+2\) the free-stencil exponent is \(1-1/(D-2)\) rather than \(1-1/(D-1)\) for the single \((D-1)\)-dimensional vertex-only simplex. This is a simultaneous integral construction, not the [finite-bank logarithmic construction](slack_seminar_logarithmic_overhead_every_fixed_sparse_distance_20261210.md), whose field bank must be fixed in advance.
