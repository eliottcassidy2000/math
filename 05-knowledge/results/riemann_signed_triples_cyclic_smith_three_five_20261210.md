# Two signed triples, one trace, and different cyclic Smith clocks

December 10, 2026. This gives an integral, independently testable connection between the two triples in the [Moore–Platonic and level-11 comparison packet](https://github.com/eliottcassidy2000/math/commit/5a568890). Read a triple as the coefficients of a polynomial in a cyclic shift on \(d\) sites. The underlying matrices are integral. The unsigned comparison isolates the first appearance of **5-torsion from three labels**, distinct from the [consecutive-three-label 3-torsion](https://github.com/eliottcassidy2000/math/commit/b41f34c175c49efc59f6ba1146ad3cde21ff15ad).

## 1. Exact cokernels for every circumference

Put \(R_d=\mathbf Z[x]/(x^d-1)\). For \(A(x)=2-5x+3x^2=(x-1)(3x-2)\),
\[
 R_d/(A)\simeq \mathbf Z\ \oplus\ \mathbf Z/(3^d-2^d).
\]
Indeed the augmentation kernel of \(R_d\) is the image of \(x-1\), is saturated, and is identified by multiplication by \(x-1\) with \(\mathbf Z[x]/(1+x+\cdots+x^{d-1})\). Thus the finite part is the latter cyclic module with \(3x=2\) imposed. The relation \(3(1-x)=1\) identifies this ring with \(\mathbf Z[1/3]/((3^d-2^d)/3^{d-1})\). The augmentation splits as an abelian-group map by sending \(1\) to the class of \(1\). This includes \(d=1\) by reading \(\mathbf Z/1\) as zero.

For \(B(x)=-1+5x-7x^2\), multiply by the unit \(-x^{-2}\) and invert \(x\). The resulting monic quadratic is \(g(t)=t^2-5t+7\). Let \(\omega^2+\omega+1=0\) and \(\beta=3+\omega\). Then
\[
 R_d/(B)\simeq\mathbf Z[\omega]/(\beta^d-1).
\]
If \(\beta^d-1=a+b\omega\), its nontrivial Smith slots, allowing ones, are
\[
 g_d=\gcd(a,b), \qquad (a^2-ab+b^2)/g_d .
\]
Multiplication by \(a+b\omega\) has matrix \(\left(\begin{smallmatrix}a&-b\\b&a-b\end{smallmatrix}\right)\), so its entry gcd and determinant give the formula. Its norm is never zero, because \(|\beta|=\sqrt7\). In the other stencil, scaling \(t=3x\) gives \(3A(x)=(t-2)(t-3)=t^2-5t+6\). Thus these are genuinely **trace 5, determinants 6 and 7**, with discriminants \(1\) and \(-3\): a split algebra versus the Eisenstein algebra. Scaling here is an identity of polynomials, not an integral change of shift variable at the prime 3.

The shifted Eisenstein integers are the vertices of a triangular lattice; their planar Voronoi cells are regular hexagons. Its integral comparison uses norm and conjugation, not just the trace. For example, the first stencil at \(d=3\) has one free slot and torsion 19; the second has slots \(18,18\). At \(d=8\) the first has torsion 6305 plus its free slot; the second has slots \(5,1{,}153{,}815\).

## 2. Exact 3-adic and 5-adic clocks, with a marked conjugation

The finite \(5\)-primary part of \(A\) is zero at odd \(d\), and one cyclic slot of exponent \(1+v_5(d)\) at even \(d\): the reduced ratio \(3/2=-1\bmod5\) has order two, and \(3^2-2^2=5\). Its finite \(3\)-primary part is always zero. The corresponding behavior of \(B\) is:

* **At 3:** \(\mathbf Z_3[\omega]\) is a ramified quadratic DVR with uniformizer \(1-\omega\). If \(3\nmid d\), then \(\beta^d-1\) has uniformizer valuation one because \(\beta-1=2+\omega\) does. This gives one slot of exponent one. If \(3\mid d\), use \(\beta^3-1=18(1+\omega)\) to obtain two slots, both of exponent \(1+v_3(d)\).
* **At 5:** this is an unramified quadratic DVR, \(\beta^2=3\bmod5\), and \(\beta\) has order eight in its residue field. Since \(\beta^8-1=5(-301+253\omega)\) with unit quotient, there is no 5-primary part unless \(8\mid d\), and then there are two slots of exponent \(1+v_5(d)\).
* **At 2:** the unramified quadratic residue has \(\beta\) of order three. The identities for \(\beta^3-1\) and \(\beta^6-1=36(1+10\omega)\) give two slots of exponent \(1+v_2(d)\) for \(3\mid d\), none otherwise. For the latter identities at 7, the \(\beta\) residues are zero and an element of order six; \(N(1+10\omega)=91\) gives valuation one in the unit factor and none in the other. Thus \(B\) has one slot of exponent \(1+v_7(d)\) when \(6\mid d\), none otherwise, matching the finite 7-clock of \(A\) since \(3^6-2^6=665\).

The exponent statements use the binomial lifting rule \(v_p((1+u)^m-1)=v_p(u)+v_p(m)\) once \(v_p(u)>1/(p-1)\), with the listed first powers covering the borderline case at 2. In particular, on every \(d\) divisible by eight the three marked 5-primary torsion slots of the pair have the **same** exponent but distinct origin: one from a split cyclic factor, two from an inert quadratic factor.

Write \(J\) for Eisenstein conjugation and \(M_\beta\) for multiplication. The actual distinguished lines in this model are \(\mathbf Q_5\cdot1\) and \(\mathbf Q_5\cdot\beta\), independent, with ordered frame \((1,\beta)\); \(J\) fixes the first line and sends \(\beta\) to \(5-\beta\). Its reduction is field Frobenius, fixing \(\mathbf F_5\) and negating \(\beta\bmod5\), since \(\bar\beta=5-\beta\). There is an exact commutator
\[
 [M_\beta,J]=M_{\beta-\bar\beta}J,\qquad
 [M_\beta,J]^2=3I,\qquad\det[M_\beta,J]=-3.
\]
In the integral \((1,\omega)\)-frame it is \(\left(\begin{smallmatrix}1&1\\2&-1\end{smallmatrix}\right)\). Compare the **formal** level-11 \(3,2\) commutator with square \(5I\) and determinant \(-5\): the integers exchange roles, but our operator \(J\) is the Galois automorphism of an unramified coefficient field, **not** the crystalline Frobenius of the elliptic curve. The local Hodge/image pair from level 11 and this lattice/image pair are analogous marked frames, not identified realizations. This does not construct an absolute shtuka.

## 3. The first three-label 5-cut folds an octagon onto a square

For an unsigned cyclic mask \(1+x^i+x^j\) with three distinct labels modulo \(d\), the smallest possible orbit length with a nonzero Smith slot divisible by five is **eight**. Here is a direct exclusion for \(d<8\). Orders 1 and 2 give sums of three signs which are never zero mod 5. At order 3 vanishing forces equal multiplicities of the three residues, hence genuine characteristic-zero vanishing. At order 4 for \(d<8\) all three roots are distinct in \(\mathbf F_5^*\), and three distinct nonzero values cannot sum to zero. At order 6, reduce in the basis \(1,\zeta_6\): every coordinate of a single power is \(0,\pm1\), so a three-term sum can vanish modulo five only if both integer coefficients vanish. At \(d=5\) the only root is 1 and the value there is 3, despite multiplicity in \(x^5-1\). At order 7 the minimal polynomial modulo five has degree six (5 has order six modulo 7) and is the full seven-term cyclotomic polynomial. There is no new root there. For \(d\ne5\) in this range the reduction of \(x^d-1\) is squarefree, so these root tests imply no extra mod-5 nullity beyond the rational one.

At \(d=8\), primitive eighth roots have \(\zeta^2=\pm2\in\mathbf F_5\); they also give no vanishing, since the even powers lie in \(\mathbf F_5\), the odds on the independent line \(\zeta\mathbf F_5\), and each line has four distinct nonzero values. Instead order four makes the cut. The octagon folds onto a square, and there must be an **opposite pair on one of the two alternating inscribed squares, plus one vertex on the other square**. Indeed two values must agree (three distinct ones never sum to zero), and the third must be \(-2\) times the repeated value, an odd power of a primitive fourth root in one of its two orientations. These supports form one translation-and-unit-multiplier orbit represented by \(\{0,1,4\}\). The integral quotient is exactly \(\mathbf Z/15\): the relations \(x^4=-1-x\), \(x^8=1\) give \(x(x+2)=0\); since \(x\) is a unit, substitute \(x=-2\) to obtain 15. This is an actual 3-label to 5-torsion mechanism using square geometry, separate from the triangular/hexagonal Eisenstein norm model.

In a full modular multiplication mask on units the earliest **modulus** is instead 13. The unit group is cyclic of order 12 and \(2\) is a generator; the labels \(\{1,2,3\}=\{1,2,2^4\}\) use the same signed reduction at the order-four characters. The 12-cycle determinant of \(1+x+x^4\) is 45 (integer elimination), so the reduction detects honest torsion. Below 13 the only unit groups with at least three labels are cyclic of orders \(4,6,10\), or elementary abelian of exponent two. The order-10 case in characteristic five has only the roots \(1,-1\), and the other cases were excluded above (the exponent-two character values are signs). Nonunit rows of a unit-label mask are zero and add no torsion.

The plane-tiling geometries here prove the stated norm and fold tests. The [inscribed cube/Petersen construction on the fivefold Platonic packet](https://github.com/eliottcassidy2000/math/commit/5a568890) is a separate geometric bridge: the square fold here does not turn a triangle into a solid. Compare also the [triangular, square and hexagonal quotient rings of the marked Hamilton seam](riemann_cayley_layered_domino_first_surplus_20261210.md), where retaining the lift mark likewise prevents a false quotient identification, but the rank test there is binary and not an integral Smith group.

## Replay

Direct integer row and column Smith elimination on the original signed circulants agrees with both formulas at every \(1\le d\le40\). Exhaust the unsigned supports containing zero at \(3\le d\le8\): exactly six at \(d=8\) have the 5-slot; all have the lone nontrivial slot 15, and none at smaller \(d\) has 5-torsion. The two elementary signed examples \(d=3,8\) can also be checked just by multiplying \(\beta\) successively via \((a,b)\mapsto(3a-b,a+2b)\) for the coefficients of its powers.
