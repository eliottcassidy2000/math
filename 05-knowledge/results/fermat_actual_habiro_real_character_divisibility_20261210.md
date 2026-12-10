# The dyadic Habiro fiber powers admit a real-character divisibility bound

December 10, 2026. [The real/imaginary exponent dichotomy](https://github.com/eliottcassidy2000/math/commit/a53f0cea) says the actual dyadic Habiro algebra has nonzero fiber powers of every order over fields with a real place, whereas its ordinary arithmetic restriction to totally imaginary fields has exact exponent three. The following gives a stronger integral-to-real filtration statement in the ordinary derived category of discrete \(\mathbb F_2\)-representations: **the \(n\)-th fiber power factors through the \((n-2)\)-nd power of the complexification character, for every \(n\ge2\)**. The argument does not identify a base-changed analytic pushforward, and uses only restriction of the arithmetic algebra.

Let \(K\) have a real place, \(k=\mathbb F_2\), \(L=K(i)\), and \(\alpha\in H^1(G_K,k)\) be the class of \(L/K\). For any nonzero unital algebra \(A\) in \(D(G_K,k)\), write \(i:I=\operatorname{fib}(k\to A)\to k\). Then there is a factorization in the ordinary arithmetic category
\[
 I^{\otimes n}\longrightarrow k[-(n-2)]
   \xrightarrow{\alpha^{n-2}[-(n-2)]} k,\qquad n\ge2,
\]
whose composite is \(i^{\otimes n}\). The first arrow need not be canonical.

## The higher division lemma

Let \(B=\operatorname{Coind}_{G_L}^{G_K} k\), the regular two-point marking. Its nonsplit extension \(0\to k\to B\to k\to0\) has class \(\alpha\). Therefore for \(s\ge0\) there are triangles
\[
 k[-s-1]\xrightarrow{\alpha[-s-1]} k[-s]\longrightarrow B[-s].
\]
For any \(X\) in cochain degrees \(\ge n\), the obstruction to dividing a map \(X\to k[-s]\) by the displayed copy of \(\alpha\) is its composite to \(B[-s]\). By coinduction this latter mapping group is
\[
 \operatorname{Hom}_{G_K}(X,B[-s])
   =\operatorname{Hom}_{G_L}(X|_{G_L},k[-s]).
\]
The trivial module over the totally imaginary \(L\) has injective dimension at most two ([Milne's arithmetic cohomological-dimension bound](https://math.stanford.edu/~conrad/BSDseminar/refs/MilneADT.pdf#page=32); the finite-quotient injectivity step is given in the [dyadic dichotomy proof](https://github.com/eliottcassidy2000/math/commit/a53f0cea)). Thus the group on the right vanishes for \(s+2<n\), because \(k[-s]\) has an injective resolution in cochain degrees \(s,\ldots,s+2\). Exactness of the triangle gives a lift \(X\to k[-s-1]\). Iterating for \(s=0,\ldots,n-3\) divides the original map by \(\alpha^{n-2}\); no chosen nullhomotopy on the analytic side is required.

For the unit-fiber application, first truncate \(A\) to cochain degrees \(\ge0\) *as an object under \(k\)*. The unit is injective on \(H^0\), since the forgetful functor to complexes of vector spaces is conservative and monoidal, and the underlying nonzero unital algebra has nonzero unit class. The truncated fiber \(I'\) is in cochain degrees \(\ge1\), so \(X=(I')^{\otimes n}\) is in cochain degrees \(\ge n\). Applying the lemma to \(X\to k\) and precomposing \(I^{\otimes n}\to X\) proves the formula.

This also gives a precise lifting range: for each division step with \(s+3<n\), the lift is unique as a morphism in the homotopy category, since the preceding mapping group to \(B[-s-1]\) vanishes too. At the last step only surjectivity is guaranteed. In degree two for the actual Habiro algebra the loss of two is unavoidable: a factorization of the square through even one \(\alpha\) would kill it over \(K(i)\), contrary to the nonzero imaginary square in the dichotomy. We do not assert optimality of divisibility for every larger \(n\).

## What the real character proves for the actual chart

The actual affine unit is connective and kills degree-one arithmetic classes under realization, as in [the odd-primary analysis](fermat_actual_habiro_exact_odd_exponent_connective_unit_20261210.md) and its [dyadic transfer](https://github.com/eliottcassidy2000/math/commit/a53f0cea). The complexification character itself factors through \(i[1]\) and has all powers nonzero at any real decomposition group, \(H^*(C_2,k)=k[\alpha]\). Thus the formal upper filtration bound above does not imply nilpotence: it identifies the real character through which all sufficiently high powers can pass. In the ordinary mod-2 real arithmetic category, the unit is not compact (the sign quotient splits along complex conjugation, reducing compactness to the nonperfect trivial module over \(k[C_2]\)). The compact-unit converse in [Scholze's Corollary 8.16](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=75) cannot be used there to infer finite descendability from geometric surjectivity.

Archive bridges: [the marked Bockstein decoder](https://github.com/eliottcassidy2000/math/commit/568c267e08667c54f72e5752699cdac697f32e55) suggests making the factor a particular cohomology class rather than a numeric depth; [biquadratic symmetry splitting](https://github.com/eliottcassidy2000/math/commit/e7f877ca0b01804aa36a890f08193fa15508f7a7) suggests tracking which invariant survives a quadratic extension; [the quaternion ladder](https://github.com/eliottcassidy2000/math/commit/036ad537edf1351514ab69dfddee8d9569ccbc8d) suggests why the first surviving imaginary square needs two distinct norm-class inputs (for \(\mathbb Q(i)\), the witness uses \(2\) and \(5\)).
