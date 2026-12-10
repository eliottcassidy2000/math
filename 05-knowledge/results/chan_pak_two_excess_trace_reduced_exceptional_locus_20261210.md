# Reduced exceptional locus of the two-excess weighted trace

2026-12-10. The [two-excess trace calculation](https://github.com/eliottcassidy2000/math/commit/001716f44df22c3e53917064f96389083b66ce45) represents the extra unmarked kernel by one row over the symmetric bias ring; the [decoded Hilbert series](https://github.com/eliottcassidy2000/math/commit/10c30fd7e64833d0f21eaebd83ff04611cfca265) counts the separate geometric mechanism. Here the reduced base locus of the unmarked row has an explicit coincident-root decomposition, including components with simple zero that do not occur in the ordinary discriminant picture.

Work over an algebraically closed field of characteristic zero. Let \(P(X)=\prod_{i=1}^q(X-z_i)\), and view \(S=\mathbf k[e_1,\ldots,e_q]\) as the coefficient ring. Our row on the basis \(1,X,\ldots,X^{q-1}\) of \(S[X]/P\) has entries
\[
 T_j=\sum_{i=1}^q z_i^{3+j}P'(z_i),\qquad 0\le j<q .
\]
Let \(J=(T_0,\ldots,T_{q-1})\). The reduced zero set of \(J\) consists exactly of the polynomials with **no simple nonzero root**. Its irreducible components are indexed by triples of integers \(a,b\ge0\), \(e\in\{0,1\}\) with \(2a+3b+e=q\), and are the closures of the loci
\[
 P(X)=X^e A(X)^2 B(X)^3
\]
with monic \(A,B\) of degrees \(a,b\), all their roots distinct and nonzero and with no root in common. The component dimensions are \(a+b\). In particular the zero set has dimension \(\lfloor q/2\rfloor\), codimension \(\lceil q/2\rceil\), and need not be equidimensional (e.g. \(q=6\), three double roots or two triple roots).

**Proof.** Group the trace summands by the distinct roots \(\alpha\). The grouped coefficient of \(\alpha^j\) is \(m_\alpha\alpha^3P'(\alpha)\). The first as many rows as there are distinct roots give an invertible Vandermonde, so all the \(T_j\) vanish exactly when all these coefficients do. Repeated roots already have \(P'(\alpha)=0\); simple nonzero roots have nonzero coefficient. This also explains why singularities of the row cannot be read from the discriminant alone.

Every multiplicity at least two can be partitioned into twos and threes. This includes a multiple zero, whose new double/triple roots are allowed to coalesce at zero. A simple zero instead has to be one fixed factor \(X\). This shows every allowed polynomial is covered by the listed closures. For each \((a,b,e)\), the polynomial parameter map from the ordered \(a+b\) roots has closed image: the parameters are all integral over the image coordinate ring, since each satisfies the monic polynomial \(P\). The image is irreducible, and the map has finite fibers, hence its dimension is \(a+b\). Finally a generic pattern of distinct double/triple nonzero roots and possibly one simple zero cannot arise from another such pattern by merging: no sum of two multiplicities at least two is two or three, a simple zero cannot be produced by merger, and the fixed factor \(X\) cannot disappear. Thus none of these closed images is contained in another.

Off this reduced locus the trace row is locally split surjective, and its kernel is locally free of rank \(q-1\). The result describes the **reduced** exceptional locus only: it does not claim the row ideal is radical or identify its full scheme multiplicities.

## Archive draws

- [Collatz coalescence](https://github.com/eliottcassidy2000/math/commit/efebf786): count a class only after identifying which collisions can merge it.
- [Paley golden resolvent](https://github.com/eliottcassidy2000/math/commit/45813da4): diagonalize a marked recurrence before inferring what its scalar readout loses.
- [GRH scalar sign and growth criteria](https://github.com/eliottcassidy2000/math/commit/814a7c12): the arithmetic use case motivated separating a reduced zero locus from the actual scalar trace.
