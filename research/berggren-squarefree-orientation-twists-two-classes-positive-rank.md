# Squarefree Berggren orientation twists with positive-rank Jacobian

The [local mod-40 classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) distinguishes local existence from a rational point. There is an unconditional quantitative supply from **actual primitive Berggren parents**, in both residue classes, and the witnessed twists supply nontorsion points on their own Jacobians.

Put
\[
F(m,n)=3m^4-16m^3n+30m^2n^2-32mn^3+27n^4,\qquad
C_{-D}:Y^2=D F(t,1).
\]
Count squarefree \(D\le X\) actually represented by \(F\) at \(m>n>0\). Then **each of \(D\equiv3,27\pmod {40}\) contributes \(\asymp\sqrt X\)**, and apart from finitely many exceptions each such \(D\) has a nonzero-rank orientation Jacobian. We count this represented squarefree subset, not all soluble twists or all locally soluble twists.

## Keep the Berggren chamber and the mod-40 mark

Use two integral changes of chart
\[
(m,n)=a(2,1)+40b(3,2),\qquad
(m,n)=a(8,3)+40b(5,2).
\]
For \(a,b>0\) both stay inside the actual parent chamber. The corresponding two binary forms \(G(a,b)=F(m,n)\) have nonzero discriminant and irreducible degree four, by invertible rational change from the [quartic with regular biquadratic root field](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md). They have no fixed square divisor: at \((a,b)=(1,0)\) their values are \(3\) and \(267=3\cdot89\). If an output is squarefree then \(a\) is coprime to \(40\), for otherwise a prime dividing \(\gcd(a,40)\) divides both \(m,n\) and its fourth power divides the output. Thus \(a^4\equiv1\bmod40\) and the two marked families have residues \(3\) and \(27\) respectively. Squarefree output forces \(\gcd(m,n)=1\) and opposite parity, since both odd would make \(F\) zero mod four. So these are actual primitive Pythagorean parents. Every represented \(D=F(m,n)\) gives the rational point
\[
 (t,Y)=(m/n,D/n^2)
\]
on \(C_{-D}\).

[Greaves's binary-form squarefree sieve](https://academic.oup.com/qjmath/article-abstract/43/1/45/1705827) applies to each transformed form: every irreducible factor has degree at most four and there is no fixed square divisor. It gives \(\gg B^2\) positive pairs \(1\le a,b\le B\) with squarefree output. Taking \(B\) a sufficiently small fixed multiple of \(X^{1/4}\) confines the outputs to \([1,X]\). These pairs yield \(\gg\sqrt X\) **distinct** values as follows. By [Stewart–Xiao, Lemma 2.6](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/ontherepresentationofkfreeintegersbybinaryforms.pdf), the number of values up to \(X\) having inequivalent integral representations under the form's rational automorphisms is \(O_\epsilon(X^{3/8+\epsilon})\) for a definite quartic. By the [primitive Thue bound](https://uwaterloo.ca/pure-mathematics/sites/default/files/uploads/documents/s0894-0347-1991-1119199-x_0.pdf), any such squarefree value contributes \(O_\epsilon(X^\epsilon)\) pairs: squarefree values only have primitive representations. Discarding them costs \(o(\sqrt X)\) pairs. The remaining values each contribute at most the finite order of the rational automorphism group. Positive definiteness of \(F\) bounds all represented pairs with \(F\le X\) by \(O(X^{1/4})\) in each coordinate, giving the matching upper bound for this subset.

## The witnessed rational points carry a rank consequence

Write \(C:Y^2=-F(t,1)\), with Jacobian \(E:y^2=(x+1)(x+2)(x-3)\), and let \(\iota\) be the cover involution. The divisor-class map \(P\mapsto [P-\iota P]\) from \(C\) to \(E\) is nonconstant (over an algebraic closure it is multiplication by two followed by translation in a genus-one coordinate). The above rational point on the twist corresponds to a point \(P\) on \(C\) over \(K=\mathbf Q(\sqrt{-D})\); conjugation in \(K\) sends \(P\) to \(\iota P\). Hence the displayed class is anti-invariant and represents a rational point of the quadratic twist \(E^{(-D)}\).

Only finitely many such \(P\) can map to torsion: torsion of \(E\) over *all* quadratic fields is bounded by a single exponent. Indeed at the two good primes 3 and 11 the prime-to-residue-characteristic torsion injects into the reductions over \(\mathbf F_9,\mathbf F_{121}\), respectively. Their orders are 16 and 128: count 4 and 8 points over \(\mathbf F_3,\mathbf F_{11}\), respectively, and use the degree-two trace formula. Thus no odd torsion order is possible, and the order of a torsion point divides 16. The nonconstant divisor-class map has finite fibers over this finite torsion set. Its exclusions eliminate only finitely many represented squarefree \(D\). It follows that the twist Jacobians attached to these two square-root-sized families have rank at least one except finitely often.

Nothing here says that a twist picked in advance will have a rational point, nor applies the parent-cone sieve to the sparsely chosen Fermat spine.
