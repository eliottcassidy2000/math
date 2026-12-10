# An integral Hall–Smith basis for interacting damaged stars with a spacious core

December 10, 2026. Extends the [primitive sparse Smith theorem](tournament_sparse_swap_full_integral_poisson_free_defect_20261210.md) from disjoint degree-\(r-1\) stars to arbitrary degrees and overlapping neighborhoods. A common ambient exterior basis makes the entire answer diagonal: Hall failure turns the Smith slots of particular smaller blocks into free coordinates, leaving every other slot unchanged.

Let a graph have a clique core and an independent marked set \(I_0\), with arbitrary edges from \(I_0\) to the core. Let \(U\) be the union of the marked vertices and all their core neighbors, and \(O=V\setminus U\). Assume \(|O|\ge2r+1\) and anchor the root coordinates at a vertex of \(O\). For \(R\subseteq U,\ |R|\le r\), let \(I=R\cap I_0,\ J=R\setminus I,\ s=r-|R|\). Say \(R\) passes if \(I\) has an injective matching into its core neighbors outside \(J\).

**Integral law.** The full ambient quotient by the surviving swap lattice is the direct sum, over these \(R\), of
\[
 \begin{cases}
 \Lambda^s W_O/D_s(K_O),& R\text{ passes},\\
 \mathbb Z^{\binom{|O|-1}{s}},&R\text{ fails}.
 \end{cases}
\]
Use \(D_0=\Lambda^0 W_O=\mathbb Z\). With no damage the quotient is the same sum with every block of the first kind. Thus \(D_r(G)\subset D_r(K_V)\) is always primitive, and the failed groups have free rank \(\sum_{\rm fails}\binom{|O|-1}{r-|R|}\); in the ambient space they replace **their own** old torsion slots by free directions. It is only when all failed groups have \(s\le1\) that every original binary factor survives. This distinction matters for a deeper deficient star.

## Exact projection and support restriction

Contraction of the coordinate of one nonanchor label \(a\) sends \(D_k(K_n)\) onto \(D_{k-1}(K_{n-1})\) when \(n\ge2k\): a matching involving \(a\) projects to the remaining matching, and any such target has a spare partner for \(a\). Its kernel for \(n\ge2k+1\) is exactly \(D_k(K_{n-1})\). Inclusion is immediate; equality follows by comparing the ambient split sequence with the [complete integral indices](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md), whose exponents obey Pascal. Thus repeated projection and support restriction preserve the exact difference lattice, not just its rational span. The hypothesis on \(O\) leaves enough room at every step here.

## Choose a common ambient basis that also respects permitted edges

Order the indices \(R\subseteq U\) first by number of marked labels, then by size. For each \(R\), use the [named unimodular cube basis](tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) \(w_i\) of \(\Lambda^s W_O\), with exact multiples \(d_iw_i\) a basis of \(D_s(K_O)\). Crucially an expression of \(d_iw_i\) as a sum of allowed complete matchings can be restricted to a board of at most \(2s+1\) vertices inside \(O\): the cube uses at most \(2s\) named labels plus the anchor, and its unmatched filler is paid by the disjoint-swap exponent theorem on this small board. This leaves room for \(|R|\) fixed spare partners in \(O\), because \(|O|\ge2r+1\).

Lift the **ambient** vector \(w_i\) by wedging in one factor for each label in \(R\), using these fixed partners as follows.
* If \(R\) passes, match the marked labels to chosen distinct neighbors in \(U\setminus R\) and the core labels in \(J\) to fixed spares in \(O\).
* If \(R\) fails, pair all labels in \(R\) to fixed spares in \(O\) using the unrestricted board.

Orient the lifted vector so its coefficient exactly at \(R\) is \(w_i\). Choosing the alternative endpoint of a marked-to-core factor strictly lowers the marked count of its \(U\)-support. Choosing a spare for a core label lowers the size. Hence all other supports are earlier. The lifted \(w_i\)'s are a unimodular ambient basis by this triangular property. The multiple \(d_i\) of each lift is in the complete-board difference lattice, since its fixed pairs avoid the entire small board used to express \(d_iw_i\). If the group passes then the same representation uses only allowed pairs.

To see these multiples give *all* of \(D_r(K_V)\), take the latest nonzero \(U\)-support \(R\) of a vector in it. Contracting the coordinates \(R\) leaves no remaining \(U\) labels, since strict supersets would be later. Exact projection and deletion force the coefficient to lie in \(D_s(K_O)\). Subtract its linear combination of the lifted multiples and descend. This also proves that the ambient Smith values assigned to the group really are \(d_i\).

Every legal generator has zero coefficient at any failing \(R\): each marked coordinate it selects must have a distinct real partner outside the other selected labels. Conversely an element of the complete difference lattice supported only on passing indices can be reduced using passing lifts alone, since every such lift is allowed and cannot introduce a failing support. Thus precisely the passing multiples generate the allowed lattice, proving the diagonal formula.

In the sparse setting the same result applies if the core is only virtual: whenever it can route each generator's core-core pairs by vertex-disjoint paths avoiding the already matched core endpoints of marked edges, expand the virtual differences by telescoping along those paths as in the [linked-core transfer](tournament_sparse_swap_lattice_exact_hitting_time_linked_core_20261210.md). This covers overlapping neighborhoods with a spacious linked reserve, even at degrees where the lost groups carry higher Smith values.

## A smallest Hall failure controls the deepest lost carry

Let \(N(S)\) denote the union of the core neighbors of a nonempty marked subset \(S\subseteq I_0\). The smallest cardinality of a failing index is
\[
 \tau=\min_{\varnothing\ne S\subseteq I_0}\max\{|S|,\ |N(S)|+1\}.
\]
Indeed, a Hall witness \(S\) needs at least \((|N(S)|-|S|+1)_+\) of its neighbors placed in \(J\); choosing precisely that many and taking \(I=S\) attains the bound. Thus if \(\tau>r\) the entire lattice survives. If \(\tau\le r\), the deepest Smith carry that can be removed has exponent \(2^{\lfloor(r-\tau)/2\rfloor}\), with exponent 1 interpreted as losing only a unit slot. In particular \(\tau=1+\min_v\deg(v)\): taking one vertex attains that value, and a union of neighborhoods cannot be smaller. Overlaps do not deepen the largest lost carry, but can add failing indices and hence change its multiplicity; for a given index each single vertex can have an available partner while the group has no injection.

For disjoint closed neighborhoods \(C_v=\{v\}\cup N(v)\), put \(b_v=|C_v|\). The number of originally \(2^j\)-divisible slots turned free, \(j\ge0\), is explicitly
\[
 L_j=\sum_{\varnothing\ne S\subseteq I_0}(-1)^{|S|+1}
       \binom{n-1-\sum_{v\in S} b_v}{r-2j-\sum_{v\in S} b_v}.
\]
Indeed an outside set fails exactly when it contains a whole closed neighborhood. Apply inclusion–exclusion and sum the reservoir binomial \(\binom{|O|-1}{r-|R|-2j}\) by Vandermonde. Take negative lower indices as zero. At \(j=0\) this gives the number of free slots, while \(L_j-L_{j+1}\) gives the exact number of original slots of order \(2^j\) that were lost. This includes the unit slots at \(j=0\).
