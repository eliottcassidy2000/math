# Exact rational rank loss from one deficient vertex in the tight swap lattice

December 10, 2026. Extends Kaczynski's missing-coordinate census and Gauss's degree-\(r\) hidden determinant. With one altered star, the loss is exactly a binomial coefficient; the apparent missing coordinates and the extra linear comparisons form two adjacent Pascal terms.

Take \(n=2r\), a distinguished vertex \(v\), and a graph with all edges present except possibly edges at \(v\). Suppose \(v\) has \(d\ge3\) neighbors, and let \(D_r(G)\) be the span of the allowed matching wedges. Then its rational codimension in \(\Lambda^r W\) is
\[
 \begin{cases}
 \binom{2r-d}{\,r-d\,}, & 3\le d\le r,\\
 0,& d\ge r+1 .
 \end{cases}
\]
In terms of the \(m=2r-1-d\) nonneighbors (not counting \(v\)), the two contributions are \(\binom mr+\binom m{r-d}\). The first consists of missing coordinates, while the second is a genuine mixed linear obstruction. For degree exactly \(r\) the coordinate part is zero but the second part is exactly one, recovering the single hidden direction in the [rational obstruction](tournament_swap_min_degree_hit_rational_obstruction_and_delay_20261210.md).

## Exact annihilator calculation

Anchor the root lattice at \(v\), with \(f_i=e_i-e_v\) for \(i\ne v\), and let \(U\) be the resulting rational space. Write \(S\) for the \(d\) neighbor indices, \(J\) for the \(m\) nonneighbor indices, \(\lambda\) for the covector that is 1 on every \(f_i\), and \(\lambda_{-u}\) for its restriction to the span excluding \(f_u\). For each permitted partner \(u\in S\), the other \(r-1\) matching pairs on the remaining \(2r-2\) vertices span the full root exterior space there over the rationals, by the [disjoint-swap theorem](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md). This is \(\Lambda^{r-1}\ker\lambda_{-u}\). Thus an alternating \(r\)-form \(B\) annihilates all allowed wedges iff
\[
 \lambda_{-u}\wedge\iota_{f_u}B=0
 \quad\text{on the complement of }u,\qquad u\in S.
\]
In particular for any \(r\)-tuple \(I\) excluding \(u\), \((\lambda\wedge B)(u,I)=B(I)\). For distinct \(u,w\in S\) outside an \((r-1)\)-tuple \(T\), skew symmetry therefore forces
\[
 B(u,T)+B(w,T)=0.
\]
Whenever at least three neighbors are outside \(T\), the three pair relations force all of these values to vanish (over characteristic zero). Thus every nonzero basis coefficient of \(B\) uses either no neighbor, exactly \(d-1\) neighbors, or all \(d\) neighbors.

Write \(\omega_S\) for the exterior product of the \(d\) neighbor coordinate covectors. The \(d-1\) terms have the form \((\iota_{f_u}\omega_S)\wedge b_u\), with \(b_u\) supported on nonneighbor coordinates. The same pair relation with exactly two neighbors missing from \(T\) gives \(b_u=b_w\): the two contractions of \(\omega_S\) anticommute, so the coefficients agree rather than negate. Write their common value \(b\), and let \(c\) be the \((r-d)\)-form on nonneighbors for the coefficient of \(\omega_S\). Thus
\[
 B=B_0+\bigl(\iota_{\sum_{s\in S}f_s}\omega_S\bigr)\wedge b+\omega_S\wedge c,
 \qquad B_0\in\Lambda^r(\mathbb Q^J)^* .
\]
Forms of negative degree are interpreted as zero. Substituting into the annihilator condition at any \(u\) yields two equations according to neighbor degree: \(\lambda_J\wedge b=0\), and
\[
 (d-1)b=(-1)^{d-1}\lambda_J\wedge c .
\]
The sign comes from moving \(\lambda_J\) past the \(d-1\) remaining neighbor covectors; the factor \(d-1\) is the value of the remaining neighbor sum on their all-ones vector. The first condition is automatic from the second. Hence \(B_0\) and \(c\) are free and determine the entire annihilator. Its dimension is \(\binom mr+\binom m{r-d}\), giving the stated formula by Pascal's identity.

## Consequence in the moving random window

In the [tight critical window](tournament_random_swap_critical_window_min_degree_gumbel_20261210.md), consider realizations with exactly one degree below \(r\), say at \(v\). With probability \(1-o(1)\) every other vertex has degree at least \(r+C\log n\), for an arbitrarily large fixed \(C\) (by the vanishing expected number in the logarithmic buffer). The uniform logarithmic-pool event also applies after deleting any fixed two vertices; the event was tested on all small pair pools, not only on perfect matchings of the original board. Thus for every permitted \(v,u\), the graph left after removing them generates its full order-\(r-1\) lattice by the same integer stencils. The damaged order-\(r\) lattice is therefore exactly the sum over the star choices \(v,u\) with these full peripheral lattices, identical to the lattice of the complete graph with only that star damaged. In particular the displayed rational rank loss is exact on the one-deficient-vertex event, not just a count of individually missing coordinates. This assertion does not identify its torsion factors or the interacting loss when several vertices are deficient.

## The damaged star creates no odd-primary torsion

The same annihilator calculation works over every field of odd characteristic, because the perimeter's characteristic-zero use of 2 was only in the three pair relations. The peripheral complete-board lattice is still full over such a field by the all-order disjoint-swap law. Put \(q=r-d\). If the characteristic does not divide \(d-1\), the formula is unchanged. If it divides \(d-1\), then \(b\) and \(c\) are independently in the kernels of wedging with \(\lambda_J\), in degrees \(q+1\) and \(q\), respectively. For a nonzero covector on \(m\) coordinates these dimensions are \(\binom{m-1}{q}\) and \(\binom{m-1}{q-1}\); they sum to the same \(\binom mq\) by Pascal. The cases \(q<0\) give zero as before (and if \(m=0\), both forms vanish by their degrees except the trivial small case, where \(d-1\) has no odd divisor). Therefore the rank is unchanged at every odd prime. With the standard integral basis this means that the torsion in the quotient by the damaged lattice is entirely 2-primary. A division by \(d-1\) occurs in the convenient rational chart, but it is not an odd arithmetic defect: at primes dividing \(d-1\), the two degrees exchange exactly the missing dimension.
