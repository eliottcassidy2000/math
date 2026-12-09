# Two winding selectors: planar squaring, exact unit-distance colors, and a genus-three joint inverse

**Proved.** The two given Gaussian winding witnesses induce planar quadratic maps that are both real-equivalent to complex squaring, but their rational quadratic-field normal forms are inequivalent. In the selector's induced norm metric each rational plane has chromatic number exactly three. Keeping only contacts that are unit length *both before and after* the squaring map instead gives an exactly bipartite graph. Requiring both marked winds to land on the same Gaussian Pell rail gives a smooth genus-three curve, so even allowing rational rather than integer imbalances there are only finitely many simultaneous exact hits.

The starting data are the [marked winding inverse](../torus_winding_positive_blocks_20261209/README.md), the [two-contact planar fold and metric obstruction](../chanpak_hadwiger_planar_folds_20261122/CONTACT-FOLDS.md), the [marked planar Jacobian](../chanpak_hadwiger_planar_folds_20261122/MARKED-JACOBIAN.md), the [norm-19 distinction between quotient and physical contacts](../hadwiger_nelson_mod19_tournament_20261208.md), and the [weighted-tournament trefoil in score/circulation coordinates](../micro_macro_descent_atlas_20261205/THE-TREFOIL-IN-SCORE-AND-CIRCULATION-SPACE.md). The knot marks here are \((3,2)\) and \((7,6)\) ordered to designate the odd leg; the underlying positive torus knot types are \((2,3)\) and \((6,7)\). No improvement to Hadwiger–Nelson or the polynomial Jacobian conjecture is claimed.

## 1. These are not the same rational planar fold

On the Gaussian imbalance rail write \(r^2-3s^2=1\) and \(W=rs/2\). If \((W_0,V_0,P_0)\) is the marked primitive norm triangle, let \(C=2P_0/W_0\). The two reads are
\[
 F_C(r,s)=(H,K)=(r^2-3s^2,\ r^2+Crs),\qquad K=L^2.
\]
The two examples have \(C=26/5,170/13\), respectively. At \((r,s)=(26,15)\) the common \(W=195\) and the output widths are \(L=52,76\), giving exactly the stated two splits. The determinant is
\[
 J_C=2C(r^2+3s^2)+12rs.
\]
In both cases \(C>\sqrt3\), so \(J_C>0\) off the origin, but the map is globally two-to-one off the origin. This is an exact instance of the repo's local-versus-global inverse distinction. It is not a nonzero **constant** Jacobian, so it does not meet [Keller's hypothesis](https://people.math.binghamton.edu/borisov/documents/papers/Frameworks_EJC_final.pdf).

The useful rational normal form is explicit:
\[
 x=r+3s/C,\quad y=s/C,\quad D=3(C^2-3),\qquad
 \left(H+\frac6{C^2}(K-H),\,\frac2{C^2}(K-H)\right)
      =(x^2-Dy^2,\,2xy).
\]
In fact \(H=x^2-6xy-Dy^2\), while \(K-H=C^2xy\). In the real embedding \(z=x+i\sqrt D\,y\) this is \(z\mapsto z^2\), proving the degree-two statement at every nonzero target. Its Jacobian-one linear changes of coordinates should not be presumed Euclidean isometries; the formula specifies the pulled-back metric.

The rational squareclasses of \(D\) are \(3\cdot601\) and \(3\cdot28393\). Both 601 and 28393 are prime, verified by trial division. They are distinct rational normal forms: the discriminant squareclass of a homogeneous Jacobian binary quadratic form is invariant under invertible rational linear changes of source and target (a square multiplier times the determinant-square of the source change). Here the Jacobian form becomes a scalar times \(x^2+D y^2\). Thus even separately chosen rational linear changes cannot turn these selector maps into the same rational squaring model. The original norm triangles were both Gaussian; the selector's rational metric fields need not be Gaussian.

### The two marked Jacobians have complementary odd-prime failures

Use integral outputs \((H,BK)\) for \(C=A/B\) in lowest terms. The marked determinants at the physical cell are
\[
\begin{array}{c|c|c}
 C& J_{(H,BK)}(26,15)&\text{factorization}\\ \hline
 26/5 &93652&2^2\cdot13\cdot1801\\
 170/13&520180&2^2\cdot5\cdot31\cdot839
\end{array}
\]
Their gcd is **4**. At every odd prime, at least one actual winding anchor has an invertible formal local Jacobian for these two integral outputs, by the usual multivariable Hensel argument. This is a concrete counterpart of the earlier two-point marked determinant test. It does not say both channels act invertibly at the same prime, nor that extracting the integer square root of \(K\) is automatic. Choosing a chart prime by prime is not the same as choosing one global winding.

The joint width-only map is a different rank test: \((r,s)\mapsto(K_1,K_2)\) is the invertible linear read of \((r^2,rs)\) since \(C_1\ne C_2\), with determinant \(2(C_2-C_1)r^2\). It is injective on \(r>0\). The fold has been removed by marking both widths, but the width square and lattice tests are still necessary.

## 2. Exact Hadwiger–Nelson-type contacts, in three distinct graphs

In the square normal form use the metric of the embedded complex field, not the untransformed \((r,s)\)-grid.

**The two rational norm planes are exactly 3-chromatic.** For either squarefree \(d=3p\) with \(p=601\) or \(28393\), work on \(\mathbb Q(\sqrt{-d})\subset\mathbb C\). The prime over 3 is ramified, fixed by conjugation, with residue field \(\mathbb F_3\). Every unit-length displacement \(u\) has \(u\bar u=1\), hence valuation zero at that prime and nonzero residue. Color each additive coset of the local valuation ring by the three residue labels, relative to a representative of that coset. No edge joins distinct cosets, and a unit edge changes residue, so this is a 3-coloring.

There is a literal odd cycle with \(p\) unit edges. Set
\[
 v=\frac{d-9+6\sqrt{-d}}{d+9},\qquad h=(p+3)/4,\qquad b=(p-3)/2.
\]
Then \(|v|=1\), \(h(v+\bar v)=b\), \(h,b\) are positive integers and \(2h+b=p\). Walk \(h\) times along \(v\), \(h\) times along \(\bar v\), and \(b\) times along \(-1\), around the three sides of a nondegenerate triangle. Its polygonal subdivision is a simple odd cycle (extra chords, if any, do not affect nonbipartiteness). Thus the lower bound is also three. These graphs have no equilateral unit triangle, since the ratio of its two sides would generate \(\mathbb Q(\sqrt{-3})\), different from either field. This is an exact rational-field result, not a claim that the whole real plane can be colored with three colors; compare [de Grey's 5-chromatic finite planar unit graphs](https://arxiv.org/abs/1804.02385).

**If the selector must preserve the same contact after squaring, the graph becomes exactly bipartite.** Define an edge when \(|z-w|=|z^2-w^2|=1\) in the common normalized metric. The factorization of the second difference gives \(|z+w|=1\), hence
\[
 |z|^2+|w|^2=1,\qquad \Re(z\bar w)=0 .
\]
Conversely these two tests suffice. On the whole real plane the nonzero components are four-point \(K_{2,2}\)'s on two perpendicular axes with complementary radii, plus the star from 0 to its unit circle. Indeed the neighbors of a nonzero vector of radius strictly between 0 and 1 are exactly the two antipodes on its perpendicular axis with complementary radius, and a two-step return stays on the original antipodal pair. On the rational planes one takes an induced subgraph of this graph. It still has an edge (0 to 1) and is bipartite. The lost odd circuit is now identified by an exact geometric test, not by counting Jacobian signs.

**The pre-selector Gaussian rotations have a large fictitious quotient clique.** The winding rotations
\[
 \rho_1=(3+2i)/(3-2i)=(5+12i)/13,\qquad
 \rho_2=(7+6i)/(7-6i)=(13+84i)/85
\]
are genuine rational unit steps, and \(\rho_2\) factors into the corresponding rotations of \(2+i\) and \(4+i\). On the additive group \(\mathbb Z[i,1/5,1/13,1/17]\), any graph using their unit powers and quarter-turns is bipartite by \(i\mapsto1\bmod2\). But reduce \(i\mapsto12\bmod29\): \(\rho_1,\rho_2,i\) have orders \(7,28,4\). Either the directions generated by \(\rho_1,i\) or those from \(\rho_2\) alone supply every nonzero difference in \(\mathbb F_{29}\), giving the quotient \(K_{29}\). A finite alphabet of 28 directions suffices in either case. This is the same physical-versus-wrapped phenomenon as the earlier norm-19 cards, now on the actual winding rotations. None of the quotient's triangles can lift as closed unit triangles upstairs.

For the original torus marks, a separate degree check makes the warning visual: on the unit circle a unit chord separates angles by \(\pi/3\). The marked powers 2 and 3 send that chord to lengths \(\sqrt3,2\); powers 6 and 7 give 0 and 1. The two marks jointly retain phase because their exponents are consecutive, but an individual projection can collapse a unit edge.

## 3. One shared norm equation and a genus-three obstruction

Eliminate \(rs\) between the two width equations. The result is the exact quadratic relation
\[
 (13L_2)^2+(16r)^2=17(5L_1)^2 .
\]
At the given common witness \((r,L_1,L_2)=(26,52,76)\), division by \(4-i\), whose norm is 17, gives
\[
 \frac{13L_2+16ri}{5L_1(4-i)}=\frac{4+3i}{5}.
\]
Thus the two ostensibly separate square-width tests combine to recover a **physical unit direction from a 3–4–5 triangle**. The \(4+i\) factor is also one of the two Gaussian factors of \(7+6i\). This is a real arithmetic relation between the two winds, not an inference from their knot names. Conversely the conic relation plus one width equation and the original Pell condition recovers the other width; integrality and positivity still have to be enforced.

To test common widths rationally, keep
\[
 t=s/r,\quad w=1/r,\quad x=L_1/r,\quad y=L_2/r .
\]
Then
\[
 w^2=1-3t^2,\qquad x^2=1+\frac{26}{5}t,\qquad y^2=1+\frac{170}{13}t.
\]
The smooth projective normalization is an eightfold multiquadratic cover of the \(t\)-line. The three squareclasses are independent over \(\overline{\mathbb Q}(t)\): each has a finite simple root not in the other two. The branch support consists of
\[
 \pm1/\sqrt3,\quad -5/26,\quad -13/170,\quad \infty .
\]
At each support point the ramification index is 2, including infinity where both linear factors are odd but give the same local ramified quadratic extension over an algebraically closed residue field. There are four points over each branch point. Riemann–Hurwitz gives \(2g-2=-16+5\cdot4=4\), so \(g=3\). The known point is \((t,w,x,y)=(15/26,1/26,2,38/13)\). Positive simultaneous candidates inject into these rational points, since \(1/w\) recovers \(r\) and the others then recover \(s,L_1,L_2\).

By [Faltings's theorem](https://doi.org/10.1007/BF01388572), the common rational candidates are finite. This is stronger than the separate integral finiteness for each winding; it is not a count or proof of uniqueness. A useful next computational split is provided by three genus-one quotients, obtained by multiplying the first radicand by the second, the first by the third, and all three together. Each has four branch points. Their differentials have distinct characters of the \(C_2^3\) deck group and pull back to a basis, so their Jacobians give an isogeny decomposition of the curve's Jacobian. This Jacobian of a curve is not the determinant of the preceding plane maps.

Finally, **any fixed finite congruence test can keep accepting both winds**. The Pell seed is \((26,15)\) from \((2+\sqrt3)^3\). For any modulus \(M\), multiply this seed by powers of a positive norm-one unit chosen to equal 1 modulo \(130M\) in \(\mathbb Z[\sqrt3]\). This is possible by finiteness of the unit group of the residue ring. The resulting unbounded positive pairs still give integer \(K_1,K_2\) in the same square residues \(52^2,76^2\bmod M\), respectively (the factor \(130\) clears the denominators and keeps \(W\) divisible by both marked legs). By the genus-three argument only finitely many can give both actual squares. This isolates the same defect as the wrapped color quotient and the marked planar Jacobian: preserving a local readout, even at every prescribed finite precision, does not by itself preserve the global physical witness.

Run [node replay.js](replay.js) for the integer checks of the block sums, square normal forms, odd-circuit lengths, local determinants, and quotient orders.
