# The exact two-excess recoloring kernel: a marked triple and one trace

2026-12-10. Extend [Kaczynski's one-extra-cycle diagonal theorem](https://github.com/eliottcassidy2000/math/commit/ee3946a77441d09691cf99ffc62af6260ecb7551). Fix \(q\ge2\) biases and \(k=q+2\) cycles, and retain \(k\) separately. Use its normalized symmetric slot polynomial \(f\) of degree \(N\) for lengths \(3+2a\), so actual weight is \(3k+2N\). Work over \(\mathbf Q\). These are formal linear ledger results, not individual-tournament collisions.

## Exact reduction

Read the full-support monomials with exactly two even exponents. The only possible occupancy is two doubled colors and \(q-2\) singles. Thus a kernel polynomial must vanish whenever two disjoint slot pairs agree; call the symmetric space of these polynomials \(I_{22}\).

For \(f\in I_{22}\), only one occupancy anywhere can survive: one tripled color and \(q-1\) singles. Indeed any block of size at least four, or any two blocks each of size at least two, contains two disjoint pairs. With neither, there must be one triple and exactly \(q\) occupied colors. With \(z_i=x_i^2\) for the squared biases and \(F_i=f(z_i,z_i,z_i,(z_a)_{a\ne i})\), the remaining readout is
\[
 \frac{k!}{3!}\left(\prod_{i=1}^q x_i^3\right)\sum_i z_i^3 F_i.
\]
Consequently the kernel is precisely \(I_{22}\) subject to the weighted trace being zero. With independently variable multiplicities, each triple is marked separately, so that stronger kernel \(K_{\rm mult}\) is precisely \(I_{22}\) with every \(F_i=0\).

## Exactly which triple values can occur

Put \(P(X)=\prod_i(X-z_i)\), \(\Delta_q(z)=\prod_{i<j}(z_i-z_j)\). The triple restrictions of \(I_{22}\) are **exactly**
\[
 F_i=\Delta_q(z)^2 P'(z_i)H_i,
\]
where \(H_i\) is polynomial in the marked \(z_i\), symmetric in all remaining \(z_a\), and transformed equivariantly when \(i\) is changed.

For necessity, each difference between unmarked centers divides \(F_i\) twice: equality gives a second pair alongside a pair in the triple, and unmarked symmetry supplies the second factor. For a marked–unmarked collision consider those four original slots, write them as \(m+u_j\) with \(\sum u_j=0\), and keep all remaining slots free. The expanded polynomial is symmetric in the four \(u_j\). Its constant term is zero, no invariant linear term exists, and its quadratic term must be a multiple of \(\sum u_j^2\). The latter coefficient vanishes since the polynomial vanishes identically on \((h,h,-h,-h)\). Substituting \((t,t,t,s)\) now supplies \((t-s)^3\). The distinct linear difference factors are relatively prime as irreducibles, so they multiply to the displayed divisor.

For sufficiency, sum over the unordered three-element subsets \(T\) of the \(k\) slots \(y\). The summand is
\[
 \Delta(y_{T^c})^2
 \prod_{a\in T,\ b\notin T}(y_a-y_b)\,
 H\!\left(\frac{\sum_{a\in T}y_a}{3};\,y_{T^c}\right).
\]
On a double-pair locus at least one of the pairs cannot lie wholly in \(T\), so each summand is zero. On a triple locus only the summand for that triple survives, giving the claimed restriction. This also gives an explicit graded right inverse.

## Quotient, explicit failure, and a one-bias repair

Let \(S=\mathbf Q[z_1,\ldots,z_q]^{\mathfrak S_q}\). The kernel of ordinary recoloring modulo \(K_{\rm mult}\) is, up to a degree shift of \(q^2-1\), exactly the kernel of the \(S\)-linear map
\[
 \mathbf Q[z_1,\ldots,z_q]^{\mathfrak S_{q-1}}\longrightarrow S,\qquad
 H\longmapsto\sum_i z_i^3P'(z_i)H_i .
\]
Here the subgroup fixes the marked root. Equivalently the source is \(S[X]/(P(X))\): the elementary symmetric functions of the \(q-1\) unmarked roots are recursively polynomials in the full elementary symmetric functions and the marked root. It is free with basis \(1,X,\ldots,X^{q-1}\). Thus the remaining computation in any degree is a single row over a polynomial ring.

For every \(q\ge2\), this map has a nonzero syzygy at degree \(q+1\), namely
\[
 H_i=\sum_{j\ne i}z_j^3\prod_{a\notin\{i,j\}}(z_j-z_a).
\]
The terms in the trace indexed by \((i,j)\) and \((j,i)\) cancel because they differ only by the sign of \(z_i-z_j\). For \(z_i=1\), one other \(z_j=2\), and all the rest zero, \(H_i=2^{q+1}\ne0\). The right inverse therefore gives an ordinary alias outside \(K_{\rm mult}\) at slot degree \(q(q+1)\), or actual weight \(3(q+2)+2q(q+1)\). This is an explicit bound, not claimed sharp for general \(q\).

For \(q=2\) the syzygy condition simplifies to \(t^3 H(t,s)=s^3H(s,t)\). Hence \(H(t,s)=s^3B(t,s)\) with \(B\) symmetric, and conversely. The new quotient starts **exactly at weight 24**, one-dimensional there, with dimension at weight \(24+2j\) equal to \(\lfloor j/2\rfloor+1\). This compares the two kernels on the fixed four-cycle stratum; it does not change the earlier unstratified two-color threshold.

There is also a minimal repair in number of additional settings. Use the ordinary experiment and a second one with just bias 1 doubled (two labels with the same probability, adjusting the allowed open box). In the all-positive, all-odd channel, doubling scales the tripled-color summand by 8 if that color is 1, and by 2 otherwise. Subtract twice the ordinary readout to isolate \(6z_1^3 F_1\) times the common prefactor. Relabeling the polynomial supplies all \(F_i\). Two settings thus recover the whole multiplicity-varied kernel on this stratum, and the explicit aliases prove why the ordinary setting alone cannot. This is a fixed-cycle-count linear probe, complementary to the [paired full-packing observables](https://github.com/eliottcassidy2000/math/commit/0acaea8c2d67f0835df3495a4bfbecf6722ceffc).

## Archive draws

- [Star-seam defect extension](https://github.com/eliottcassidy2000/math/commit/d4ed3e31): isolate a small number of tagged seam channels before extending a large census.
- [Central-rank gain stencil](https://github.com/eliottcassidy2000/math/commit/fce379a1): combine two readouts to cancel a nuisance channel exactly.
- [Orthogonal ghost-cycle block](https://github.com/eliottcassidy2000/math/commit/f81a8ef9): a coarse readout can preserve a magnitude or trace while losing the separately marked coordinates.
