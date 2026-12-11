# Both Golay sheets share exactly one integral carry tower

December 11, 2026. Continue [the two mod-3 extensions](https://app.slack.com/archives/C0CR5PHT4LR/p1796948175443269) and [the optimal all-depth repair of one sheet](https://app.slack.com/archives/C0CR5PHT4LR/p1796948543007619). Work over \(\mathbb Z_3\) with the twelve coordinate dot product and the ordered marked ports.

Let \(r_i=(V_i,1,1)\) be the six repaired **integer** norm rows, \(L_0=\langle r_i\rangle\), \(g_0=(0^{10},1,1)\), and \(w_+=(1^{10},2,1), w_-=(1^{10},1,2)\). Put
\[
 L_\pm=L_0+\mathbb Z_3 w_\pm,\qquad L_\Sigma=L_++L_-.
\]
Their reductions are the two Golay sheets \(W_\pm\), and \(W_\Sigma=W_++W_-\) has dimension seven.

**Theorem.** Modulo \(3^s\), the two repaired sheets meet in exactly the image of \(L_0\), of additive type \((\mathbb Z/3^s)^5\oplus\mathbb Z/3^{s-1}\). Their sum has additive type \((\mathbb Z/3^s)^7\oplus\mathbb Z/3^{s-1}\), and attains the minimum possible size of a stable lift of \(W_\Sigma\). In particular, **both sheets use the same carry tower**, not one tower per sheet. Even a single 3-cycle prevents a free lift of the seven-dimensional sum.

## The shared obstruction

Take a 3-cycle \(P\). On the axes it has two 3-orbits. On the twelve marks it fixes the two ports and one duad; the latter's norm column is constant with opposite signs on the two axis orbits. Write the common repaired five-space \(W_0\) as the image of the six row coefficients modulo the constant relation. For a vector of \(W_0^P\), its coefficients differ under the cycle by one common constant. On each 3-orbit that makes them an arithmetic progression mod 3, with sum zero. Thus \(W_0^P\) projects to zero on all three fixed positions. The extra invariant words \(w_\pm\) each have sum zero on the two ports modulo 3. Consequently every \(P\)-fixed vector of \(W_\Sigma\) has zero port sum.

On the other hand take the sum of two repaired rows, one from each axis orbit. Its norm \(1+P+P^2\) vanishes mod 3: the sum of both triples is the row relation. On the two ports its entries are \((2,2)\), with nonzero sum mod 3. In any stable lift modulo \(3^s\), applying the norm to a chosen lift gives \(3a\); the residue of \(a\) is \(P\)-fixed and has that nonzero port sum, since \(P\) fixes the ports individually. Thus \(\bar a\notin W_\Sigma\). After choosing seven independent lifted generators spanning an ambient free direct summand, the class of \(3a\) in its quotient has order exactly \(3^{s-1}\). This proves the minimum-size lower bound and rules out a free rank-seven lift. The same argument works on an individual sheet, with only six independent generators.

The six rows sum to \(6g_0\), and \(g_0\bmod3\notin W_\Sigma\): it is fixed and its port sum is nonzero. Adjoining \(g_0\) therefore saturates \(L_0,L_+,L_-,L_\Sigma\); in each case the original inclusion has just one elementary factor \(3\), all other factors units. The ranks are \(6,7,7,8\), respectively (the row Gram is \(12I\), and the two new vectors are independent modulo the row span). The asserted finite intersection now follows by cardinality from \(|L_+\bmod3^s|\,|L_-\bmod3^s|/|L_\Sigma\bmod3^s|=|L_0\bmod3^s|\); the inclusion of \(L_0\) in the intersection is literal.

## An exact split quadratic reader for the two sheet choices

The two choices can also be lifted as genuine isotropic **lines** after separating the common carry. Subtract the orthogonal projection onto the six-row span:
\[
 w'_\pm=w_\pm-\frac14\sum_i r_i=w_\pm-\frac32g_0 .
\]
These are invariant, still in their respective \(L_\pm\), and orthogonal to \(L_0\). On their two-dimensional \(\mathbb Z_3\)-span the Gram matrix is
\[
 \frac12\begin{pmatrix}21&19\\19&21\end{pmatrix},
\]
of determinant 20. Its two null directions mod 3 lift uniquely to two isotropic lines over \(\mathbb Z_3\). For the line reducing to \(w'_+\), use \(w'_++t w'_-\), where \(t\equiv0\bmod3\) is the unique Hensel root of
\(21t^2+38t+21=0\); the other line is obtained by swapping the ports. Thus the common row lattice remains fixed while the two sheet directions can be made exactly isotropic.

There is still **no self-orthogonal stable lift of an entire Golay sheet**, even allowing torsion. The norm obstruction supplies \(3a\) outside the free lift of its mod-3 code. Self-orthogonality mod 9 would force \(\bar a\) to be orthogonal to the whole self-dual mod-3 sheet, hence to lie in the sheet, a contradiction. Reduction from higher depth gives the same obstruction there. The split plane above localizes the failure: the two sheet directions can be lifted cleanly, but the common carry prevents lifting the entire code self-orthogonally.

For comparison with [the one-sheet complementary Gram](https://app.slack.com/archives/C0CR5PHT4LR/p1796948565994149), the saturated joint rank-eight lattice has local Gram factors \(1^4,3^4\). Before saturation, the orthogonal splitting \(L_0\oplus\langle w'_+,w'_-\rangle\) has six factors \(3\) and two units. Saturation divides its Gram determinant by \(3^2\); mod 3 the added \(g_0\) pairs nontrivially with the rows, adding rank two. Its primitive orthogonal complement is the rank-four lattice \(\{(x,0,0):Vx=0,\ \sum x=0\}\), with all four Gram factors \(3\). Thus simultaneous repair reduces the complementary torsion from five directions to four without creating a second carry.
