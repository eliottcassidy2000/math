# Fixed-winding rigidity and the finite color covers at 1105

This strengthens the [26-excess winding census](https://github.com/eliottcassidy2000/math/blob/b896e8727c3d142f5e7a33cdd21cd2554cf0f24f/05-knowledge/results/two_winding_26_square_runs_1105_and_quadratic_anchors_20261209.md). All assertions are for unit-stride touching integer intervals and the square-determinant rail; they do not assert uniqueness of other triangle directions or of arbitrary layouts.

## Global uniqueness of each given winding on the rail

Write \(r^2-3t^2=1,\ W=rt/2>0\). Fix either leg \(a\) of one of the primitive triangles and hypotenuse \(c\). Then \(a\mid W,\ P=Wc/a\). If \(N\) is the sum of the two block lengths, the square-width condition is
\[
a N^2=r(ar+2ct).
\]
Since \(r,t\) are coprime, for any prime \(\ell\mid r\) outside \(2ac\) the second factor on the right is a unit, so \(v_\ell(r)\) is even. Write \(r=\delta z^2\) with squarefree \(\delta\) supported on \(2ac\). No \(3,5,17\) divides \(r\) (modulo 3, and because \(-3\) is nonsquare modulo 5 and 17). For odd \(r\), \(t\) is divisible by 4 and \(r\equiv\pm1\bmod8\). This excludes \(\delta=13\) on the relevant legs. Therefore the first triangle and the marked odd leg of the second only require \(\delta=1,2,26\); for the marked even leg of the second the possibilities are \(1,2,7,14\).

Map to \(Y^2=X^3-(3\delta)^2X\) by \(X=3\delta^2z^2,\ Y=9\delta^2zt\). These are the same Weierstrass models as the following exact [documented rigorous integral-point tables](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q), not bounded Pell searches:

| delta | exact Cremona row | positive X with Y nonzero | X of required shape | r |
|---|---|---|---|---|
| 1 | [288d1](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999#L1119) | none | none | none |
| 2 | [576h2](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999#L2648) | 12, 18, 294 | 12 | 2 |
| 7 | [14112x1](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.10000-19999#L27804) | 28, 147 | 147 | 7 |
| 14 | [28224fp2](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.20000-29999#L55085) | none | none | none |
| 26 | [97344fa2](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.90000-99999#L48296) | 2028 | 2028 | 26 |

At \(r=2,7\), \(W=1,14\), respectively, so the marked-leg divisibility fails for all eligible legs. At \(r=26\), \(W=195\), so only the odd legs 5 and 13 survive. The signed midpoint test then gives the two previously known positive blocks, one for each triangle. In particular the fixed-direction statement does not conflict with infinitely many solutions at each fixed integral ratio \(k/r\), which change direction.

## The modular shadows and their lost bit

The four positive primitive leg pairs with shared denominator 1105 are \((47,1104),(264,1073),(576,943),(744,817)\), with signed swaps generating 32 steps. Use these as displacements on the integer numerator lattice. For a prime \(p\) dividing 1105, the displacements reduce to the two isotropic lines \(v=\pm i u\), \(i^2=-1\) in \(\mathbb F_p\); no primitive displacement becomes zero. In each line the horizontal coordinates are all the nonzero values for \(p=5,13\), and precisely the nonzero squares for \(p=17\). This follows by reducing the four displayed pairs and their signed swaps. In isotropic coordinates the quotient is therefore \(K_5\square K_5\), \(K_{13}\square K_{13}\), or \(\mathrm{Paley}(17)\square\mathrm{Paley}(17)\).

The first two require 5 and 13 colors, respectively. The last requires exactly six: in the factor graph any edge is equivalent to \((0,1)\), whose three common neighbors \(2,9,16\) are independent. Consequently there is no four-clique and, by scaling by a nonsquare, no four-element independent set either. A six-color partition is \(\{0,3,6\},\{1,4,7\},\{2,5,8\},\{9,12,15\},\{10,13,16\},\{11,14\}\). For Cartesian products, slices force at least the maximum factor chromatic number, and adding the factor colors modulo that maximum gives equality.

This is not a Euclidean coloring bound. The integer numerator lattice is bipartite by \(x+y\bmod2\), since each permitted displacement has odd square norm. A closed odd quotient walk lifts to a nonzero period \(p(a,b)\) with \(a+b\) odd. Retain the single parity bit by replacing \(p\mathbb Z^2\) with \(p\mathbb Z^2\cap\{x+y\equiv0\bmod2\}\). This gives the connected bipartite double cover of each modular graph: each step toggles the sheet, and an odd quotient circuit ensures the two sheets communicate. This is precisely the missing cover datum, rather than a new unit distance in the plane.

Finally take the integer unimodular shear \(S(x,y)=(x,y-x^2)\), in the normalized square-block chart style. A marked step \((u,v)\) becomes \((u,v-2xu-u^2)\). For every nonzero permitted \(u\) on these boards the vertical component sweeps all \(p\) values as \(x\) varies, with exactly two allowed values \(+iu,-iu\). Therefore exactly \(2/p\) of the marked edges survive if the displacement rules stay fixed. If the rules are transported with the shear, the graph is of course isomorphic instead. Constant Jacobian preserves the area, not the imposed contact rule.
