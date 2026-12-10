# Sparse parabolic tests: the exact integral chord-concurrence obstruction

[Euler's parabolic rigidity dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796879017861849) reduces sparse pair tests to an ordinary rank condition at the residue layer. There is a full integral version: it detects how many digits of a near-flex survive. For two internally rigid groups of charts it reduces to a three-column matrix of chord addresses.

Let length-two jets occur at equidistant nodes \(x_i=\pi^w a_i\), after translation, with \(w>0\) and 2 invertible. For a connected graph \(G\) of tested pairs, let \(P_G\) be the lattice passing those tests and \(P_{\rm all}\) the lattice passing all pairs. Remove the three globally compatible infinitesimal modes from the parabolic matrix. If \(\gamma_j\) are the Smith valuations of the resulting constraint matrix (add \(\infty\) for missing rank), then
\[
P_G/P_{\rm all}\cong
\bigoplus_j O/\pi^{\min(w,\gamma_j)}.
\]
In particular residue rank detects equality of lattices, but an integral Smith invariant detects the remaining precision when equality fails.

## Derivation of the exact sparse quotient

Write each slope and value after subtracting one global affine section as
\[
v_i=v_0+\pi^w z_i,\qquad
u_i=u_0+x_i v_0+\pi^{2w}U_i.
\]
These parameters are integral for any connected \(G\): the slope congruences propagate along its edges, and the pair trapezoid condition gives the value congruences modulo \(\pi^{2w}\). After subtracting the basepoint, set its \(z_0,U_0\) to zero. The only remaining tested condition is
\[
2(U_j-U_i)-(a_j-a_i)(z_i+z_j)=0\pmod{\pi^w}.
\]
Upon putting \(Y_i=2U_i-a_i z_i\), this is the parabolic comparison \(Y_j-Y_i+a_i z_j-a_jz_i=0\). The complete graph has a primitive null module given by \(z_i=Aa_i+B,\ Y_i=Ba_i+C\): on any spanning fan the unit differences of distinct addresses force the formula integrally. In the basepoint-pinned description only one of those three parameters remains; either description has a free complement of rank \(2s-3\). On it the all-pair condition is zero modulo \(\pi^w\). Thus \(P_G/P_{\rm all}\) is the kernel of the induced sparse comparison modulo \(\pi^w\), yielding the stated lattice by Smith diagonalization.

## Two rigid parts and their chord addresses

Suppose both parts pass all internal comparisons and contain at least two nodes. Subtract a single global solution so the first part is pinned to zero. The second part can move only by \(z_b=A b+B,\ Y_b=B b+C\). A bridging edge with endpoints \(a,b\) imposes
\[
 C+(a+b)B+ab\,A=0\pmod{\pi^w}.
\]
Thus the relative mark is the row \((1,a+b,ab)\), equivalently the chord of the parabola with equation \(Y=(a+b)X-ab\). Any two distinct bridging edges give two unit pivots, since equal sum and product modulo \(\pi\) would identify their endpoints. With at least two bridges there is therefore just one possible extra Smith factor: it is \(\pi^{\min(w,\gamma)}\), where \(\gamma\) is the minimum valuation of the \(3\times3\) bridge minors, \(\infty\) if all are zero or absent.

In particular, with exactly three bridges:
* If two share endpoint \(a\), and the third has endpoints \(d,e\) different from \(a\), the determinant is a unit: up to sign it is \((c-b)(d-a)(e-a)\), where \(b,c\) are the other endpoints of the first two edges.
* If the three all share \(a\), their rows are dependent identically, leaving the whole order \(w\).
* If the three form a matching, they give one exact chord-concurrence (or parallelism) test. Its valuation can be arbitrarily deep, unlike the first two cases which depend only on the graph.

The last case includes the triangular prism. With residue characteristic at least 7, take matched pairs \((-1,1),(-2,2),(-3,3+\pi^h)\) in the rescaled addresses, \(h\ge1\). The graph, all gap valuations, and the leading address residues are fixed. The first two chord slopes are zero; the third has slope \(\pi^h\). The bridge determinant is \(\pm3\pi^h\), so the prism's exact missed gluing factor is \(O/\pi^{\min(w,h)}\). The all-pair/global jet spectrum is unchanged. It is the sparse comparison that reads the deep displacement from parallelism.

This makes two distinct phenomena coexist in one framework: the complete bipartite conic flex is a graph-forced mode, while the prism can have the same number of bars and a mode that appears only to the depth its three chord addresses agree.
