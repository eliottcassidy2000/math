# One cyclic Smith defect can force the complete marked graph

Shannon's [three-root obstruction](https://github.com/eliottcassidy2000/math/commit/a81c6f3629d601b8cb18b460160e4af55dc7e1bf)
can be maximized on every number \(n\ge3\) of labeled roots.
There is a weighted-difference comparison whose **entire torsion
is cyclic**, yet every carrier preserving the labeled local
threshold partitions needs all \(\binom n2\) edges.

Give each pair \(E\) of roots its own prime \(p_E\). On the complete
graph let the weight of side \(uv\) be
\[
 a_{uv}=\prod_{\{E:\,|\{u,v\}\cap E|=1\}}p_E .
\]
The comparison rows are \(a_{uv}(x_u-x_v)\).
At the prime \(p_E\) the unit edges form exactly the two
cliques on \(E\) and on its complement. Their connected
components at depth zero are therefore the pair \(E\) and the
complement; at depth one all edges are allowed. At primes
not used in the construction every edge is a unit.

The \(p_E\)-local row lattice is the sum of all unweighted
within-clique differences and \(p_E\) times all remaining
differences. Contracting the two cliques by integral
unit-pivot operations leaves exactly one difference marked
by \(p_E\), so the only local torsion factor is order \(p_E\).
This proves that the torsion in the Smith quotient is the
single group \(\mathbb Z/\prod_E p_E\). (Free factors depend
on taking the column or row presentation; the nonunit Smith
factors are the same.)

Now any graph, even with entirely new edge weights, that
preserves these labeled threshold components must connect
the two vertices of every \(E\) within that component at
depth zero for \(p_E\). There is no third vertex in the
component, so the edge \(E\) itself is mandatory. Thus the
support required by the gluing is exactly the complete
graph, despite the single cyclic invariant. This is a sharp
support lower bound, not merely a failure of one choice of
tree. It pinpoints what is lost by recording only local
indices without recording the labels of the contracted roots.
