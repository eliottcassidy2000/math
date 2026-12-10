# The sparse swap window adds Poisson free rank and no new integral torsion

December 10, 2026. The [sparse Poisson rank law](tournament_sparse_swap_full_rank_loss_poisson_not_just_hitting_20261210.md) leaves open the binary invariant factors. [Euler's sole-star repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796875861851819) identifies one primitive loss. With disjoint low neighborhoods, *all* the sparse losses are primitive together: the only change to the full integer Smith form is a Poisson number of free directions. This is an exact lattice statement with high probability, not just a rank computation modulo several primes.

Fix \(r\ge2\) and sample \(G(n,p)\) at \(p=(\log n+(r-1)\log\log n+c)/n\). Let \(K\) be the sum-zero root lattice, \(D_r\subset\Lambda^rK\) the complete disjoint-swap lattice, and \(L(G)\) its allowed-edge version. Put \(Z=\#\{v:\deg_G(v)<r\}\). Then with high probability
\[
 \boxed{\quad
      D_r/L(G)\cong\mathbb Z^Z,\qquad
      \Lambda^rK/L(G)\cong \mathbb Z^Z\oplus(\Lambda^rK/D_r).
 \quad}
\]
The free coordinates are the named closed-neighborhood coefficients of deficient vertices. In particular the entire torsion group is deterministic on this event, with exact order-\(2^j\) multiplicities
\[
              \binom{n-1}{r-2j}-\binom{n-1}{r-2j-2}
              \quad(j\ge1)
\]
from the [complete swap Smith law](tournament_all_order_divided_contraction_smith_and_pascal_gluing_20261210.md). The free rank tends to \(\operatorname{Poisson}(e^{-c}/(r-1)!)\). For \(r=1\) the corresponding assertion is the ordinary connected-core plus isolated-vertex statement, with no swap torsion.

## Integral Hall lifting for disjoint stars

Work first in the virtual clique-core model from the sparse rank proof. Let \(C\) be the complete core, let \(L\) be an independent marked set, and let the neighbor sets \(N(v)\subset C\) of marked vertices be disjoint, each of size at least \(r-1\). Assume there are at least \(2r+1\) core vertices outside all those neighborhoods; choose an anchor \(a\) there. Write \(f_i=e_i-e_a\). For deficient stars with exactly \(r-1\) neighbors let \(S_v=\{v\}\cup N(v)\). These are all the missing \(r\)-coordinates: if a matching term uses a marked label \(v\), its partner cannot also appear in that term, so it cannot have support \(S_v\). Conversely the construction below lifts all of \(D_r\) subject to these named zero coordinates:
\[
       L(G)=D_r\ \cap\bigcap_{\deg(v)=r-1}\ker([f_{S_v}]).
\]

Let \(X\) belong to the right hand side and expand it by the marked subset of each anchored wedge. For a marked set \(I\) of maximal size in this expansion, write its coefficient as \(f_I\wedge u_I\) with \(u_I\) in the core exterior space of degree \(m=r-|I|\). Test the divided contractions of \(X\), then retain output terms having marked subset \(I\). Only contractions entirely among the core factors of this same \(I\)-term can contribute: all other terms have fewer marked labels, or a different marked subset. The anchored alternating form restricts to the corresponding core form, so \(u_I\in D_m(C)\) by the exact all-order contraction criterion. If \(I=\{v\}\) is deficient, the zero-coordinate condition additionally says \([f_{N(v)}]u_I=0\).

When \(|N(v)|>m\) for every \(v\in I\), every core matching wedge of degree \(m\) can be synthesized with at least one unused eligible partner for each \(v\). If a star has all its neighbors in the current core matching, more than \(m\) such neighbors forces one pair containing two of them. Split that pair through a spare core vertex outside all marked neighborhoods. Each term frees one of its neighbors. Proceed for all \(v\in I\): the neighborhoods are disjoint, and the spare choices do not consume a neighbor already freed for another star. Then select the distinct free partners and wedge the actual marked edges with the adjusted core generators. Its leading \(I\)-coefficient is the desired core wedge; the rest has fewer marked labels. By linearity this lifts every \(u_I\) in this case. It includes every \(|I|\ge2\), since then \(m\le r-2\), and every nondeficient singleton.

The sole exceptional lift is \(I=\{v\}\) with \(B=N(v)\) of size \(m=r-1\). In the core swap lattice \(D_m(C)\), let \(U\) be the span of matching wedges that leave at least one label of \(B\) unused. Then
\[
                          U=\ker([f_B]:D_m(C)\to\mathbb Z).
\]
If a core matching uses two \(B\)-labels in one pair, splitting it through a spare outside \(B\) expresses it in \(U\). The only other generators not already in \(U\) pair each label of \(B\) with a different outside label. Orient them by their \(B\) endpoint and order by these endpoints. They all have \(f_B\) coefficient \(+1\). Changing one partner to an unused outside label alters the wedge by a generator omitting the corresponding member of \(B\), hence by an element of \(U\). With a spare outside label, these partner injections form a connected graph under such replacements: use the spare to break a cycle of replacements whenever necessary. Thus all remaining generators represent the same class, which maps to 1 under \([f_B]\). This proves the kernel identity. Now lift every generator of \(U\) by using its avoided label as the actual partner of \(v\).

Subtract the resulting legal wedges from \(X\) and descend in the number of marked labels. The remaining vector always stays in the full swap lattice and keeps its deficient coordinates zero, since every legal generator does. The terminal core-only term belongs to \(D_r(C)\) by the same contraction test. This completes the integral, multi-star lifting.

## The quotient splits, including all binary factors

Let \(\pi\) be the map recording the \(S_v\)-coefficients on \(\Lambda^rK\). For each deficient \(v\), choose an unrestricted \(r\)-matching pairing every vertex of \(S_v\) to a distinct core vertex outside all the deficient closed neighborhoods, avoiding the anchor. Its wedge, with appropriate sign, reads 1 at \(S_v\) and zero at all the other \(S_w\)'s, because those disjoint closed neighborhoods do not occur in its support. These wedges belong to \(D_r\), and hence split \(\pi\) already on \(D_r\), not only on the larger exterior lattice. The kernel formula gives the displayed free summand and shows that the remaining torsion is exactly the unrestricted one.

In the sparse window, the [linked-core transfer and low-vertex estimates](tournament_sparse_swap_full_rank_loss_poisson_not_just_hitting_20261210.md) supply this virtual model with high probability: bounded-degree marked vertices have pairwise disjoint neighborhoods in the highly connected core; no degree is below \(r-1\); and the union of the marked neighborhoods has polylogarithmic size. Completing the core does not alter the integral lattice, by its disjoint-path realization. The deterministic theorem then applies and the same binomial factorial moments give \(Z\Rightarrow\operatorname{Poisson}(e^{-c}/(r-1)!)\).

Here the precise horizon for a new integral obstruction matters: a sparse deficient vertex removes one primitive coordinate, independent across low vertices, and does not create a new carry. The [tight-board degree-\(r\) obstruction](tournament_swap_min_degree_hit_rational_obstruction_and_delay_20261210.md) belongs to a different geometry because there is no spare core slot for this lifting.
