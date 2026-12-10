# Raised quaternion stars attain the full row-budget bound in minus type

December 10, 2026. Combines the [quaternion-uniformizer detector](https://github.com/eliottcassidy2000/math/commit/ea6bbd28b00af1a01ce2b121a1983d90ffa2c6a9), the [sharp-rank full-matrix coarse chart](absolute_artin_universal_action_matrix_coarse_chart_20261210.md), and the idea of changing detector depths at selected cube sites. Unlike the fixed weighted/block chart, both the detector lattice and the coarse chart can change. This is finite Artin comparison, not analytic descent.

For minus-type extraspecial \(G=Q_8*D_8^{n-1}\), \(n\ge4\), at the sharp total rank \(2^{2n}+2n-1+2^{n+1}\), the central mod-2 displacement can reach
\[
                             \boxed{2^n+2n}.
\]
This is the exact upper bound among **all integral detector lattices glued to the full-matrix coarse chart**, or any other coarse chart whose residual action-difference span has dimension at most \(2n\). It is not an upper bound for completely arbitrary coarse lattices.

For the upper bound, in any stable rank-\(2^{n+1}\) negative detector \(L\), an element \(g\) of order four squaring to the center acts by \(i\) over \(\mathbb Z_2[i]\). The lattice is free of rank \(2^n\) there, so \(\ker(\bar g-1)\) has dimension \(2^n\). A glue-domain submodule \(U\subset L/2L\) that maps injectively into the coarse chart has \((\bar g-1)U\) in its \(2n\)-dimensional discrepancy space. Thus \(\dim U\le2^n+2n\). The center acts as \(-1\) on the detector and \(+1\) on the coarse lattice, so its mod-2 displacement in the glued lattice is exactly the dimension of the glue graph.

## Raise the depth at \(n\) independent sites

Put \(m=n-1\). In the cube of the signed square factors use the group-ring basis \(x_S=\prod_{i\in S}(1+g_i)\). Let \(\mathcal H\) be the integral Hurwitz lattice with quaternion uniformizer \(\pi=1+i\), so \(\pi^2=2i\). At site \(S\subset[m]\) use
\[
                  x_S\mathcal H\pi^{b(S)},\qquad
 b(S)=-|S|+\mathbf1_{S\in\mathcal A}.
\]
Here \(\mathcal A\) consists of the \(m\) singleton sites and one site of size three. They all have odd parity and thus no two share an edge. The right-weighted detector is stable: along any edge the two opposite difference maps, apart from an irrelevant doubled diagonal, multiply on the right by \(\pi^d\) and \(2\pi^{-d}\) for \(d\in\{0,1,2\}\). This follows from the up coefficient 1 on \(x_{S\cup\{i\}}\) and the down coefficient 2 on \(x_{S\setminus\{i\}}\), with the normalized weights shown above. Left quaternion action commutes with all the right weights.

At any unmarked edge the two exponents are both one (up to a unit). Raising one endpoint's depth by one makes its outgoing difference zero modulo 2 and its incoming opposite a full-color unit map. This holds in both cube directions: raising the lower endpoint increases the up exponent, and raising the upper endpoint increases the down exponent. Each binary site has a two-dimensional bottom and a two-dimensional top color plane, from \(\mathcal H\pi/2\mathcal H\) and its quotient. A right-uniformizer map kills the bottom, and a right-unit map preserves it. On every site the differences \(i-1,j-1\) of the quaternion generators send top to bottom as in the Hurwitz residual model, and kill bottom.

Take \(U\) to be **all bottom colors at all sites, plus the full top plane at each selected site**. Its dimension is \(2^n+2n\). Its moved span \(R\) is exactly the sum of the bottom planes at the selected sites, of dimension \(2n\). Indeed bottom colors can move only to selected sites, top colors at those sites are square-silent, and the quaternion differences read their two bottom directions. All of \(R\) is fixed. Moreover the whole residual detector is length at most two *on \(U\)*; we only use the trace criterion on ambient detector vectors whose differences lie in \(R\).

## The trace comparison has no unpaid diagonal

Map the two bottom coordinates at each selected site into two distinct coarse rows, as follows.

* At each singleton site \(\{j\}\), a square axis is silent **into that site** precisely when its direction is opposite to the incoming axis on that coordinate. For the \(m\) units assign the \(m\) axes requiring a bit-1 target of their own coordinate to their corresponding unit sites. Assign the other \(m\) axes by a derangement, so each also lands in a silent row at a different unit site. Equivalently, pick the appropriate one of the two coordinate axes for each target bit: each coordinate has one permissible choice for its sole bit-1 unit, and the other choice for every bit-0 unit. The two rows per unit therefore give zero diagonal for **every** detector input.
* Reserve the two quaternion rows for the size-three site's bottom colors. Identify them in reverse order with the two Hurwitz fixed coordinates. In the top basis \((1,(1+i+j+ij)/2)\), the two columns of \(i-1\) are \((1+i,1+j)\) and those of \(j-1\) are \((1+j,(1+i)+(1+j))\) mod 2. As in the [two-quaternion chart](absolute_artin_q8_times_q8_full_displacement_nonstandard_coarse_20261210.md), the reverse identification makes the sum of the two diagonal entries vanish on either top basis vector. Bottom inputs give zero. This works for any detector input, not only a selected generator vector.

This gives an isomorphism \(T:R\to\mathbf F_2^{2n}\) whose matched diagonals sum to zero whenever the detector differences land in \(R\). Embed any remaining invariant directions of \(U\) in coarse protected coordinates outside the discrepancy space. The full-matrix chart has at least \(2^{2n}-1-(2n)^2\) such protected coordinates (the kernel of its surjective difference register in the sign-coordinate projection), more than enough. Lift the non-invariant glue basis by its full action matrices; they have trace zero and therefore augmentation-zero lifts. The resulting graph is injective and equivariant.

Adjoining its half-vectors preserves every integral proper-subgroup frame. The center detects the full \(U\) and hence forces any residual fixed frame to be represented in the unglued lattice. A fixed frame's detector differences must then land in \(R\): all coarse differences are discrepancy vectors, whereas the other graph directions were placed independently outside that space (a non-invariant combination cannot disappear there because it has a nonzero difference). The trace computation forbids augmentation one. Thus this lattice attains the row-budget bound without needing any triangular ordering.

The arithmetic distinction is that an independently raised quaternion site accepts full-color incoming comparisons while spending none outward. Keeping them within a single parity class is what lets every changed edge satisfy the integral depth constraints simultaneously.
