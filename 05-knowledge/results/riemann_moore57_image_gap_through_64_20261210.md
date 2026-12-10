# No Moore-57 Laplacian image weights from 59 through 64

Let G be a hypothetical degree-57 diameter-two Moore graph and L=57I−A modulo five. Every nonzero image word is either a scalar multiple of a column of L (weight 58), or has weight at least **65**. The argument counts the support outside a closed neighborhood; it does not require knowing any of the coefficients on the overlap with the subtracted column. It strengthens the [earlier marked-column analysis](https://github.com/eliottcassidy2000/math/commit/743d8513f93433af4dfb1b31040b59976f81f567).

## Kernel neighborhood bound

For a nonzero kernel word y of weight w, with support S, every closed neighborhood N[v] leaves at least 56 points of S outside it. To see this, recall the [support path budget](https://github.com/eliottcassidy2000/math/commit/13e09cf295f16c7681c9135b80fbe7a204dcdc8b): at each u∈S, writing k_x=|N(x)∩S| for outside vertices and D_u for internal length-two paths out of u,

    w−58 = D_u + Σ_(x∼u outside S)(k_x−2).

All terms are nonnegative, since an outside vertex cannot have exactly one support neighbor under the kernel equation. If v is outside S with k_v>0, choose u∈S adjacent to v; then k_v−2≤w−58. If v is in S and has d_v≥1 internal neighbors, choose one such u. Its internal path budget includes d_v−1 paths via v, so |N[v]∩S|=d_v+1≤w−56. The cases with no internal or support neighbor follow from w≥58. This proves the bound.

## Subtract a column, but measure only off the column

For an image word z=Lx we have Lz=γ·1 since L²=J modulo five. The matrix relation follows from A²=56I−A+J and 57²+56≡0, 2·57+1≡0 mod 5. If γ=0 the word is in the kernel and has weight at least 90 by the linked pair bound. Otherwise, suppose z is not a scalar multiple of a column. For **every** vertex v, z−γLe_v is then a nonzero kernel word. The column is zero outside N[v], so the kernel bound forces that many nonzeros of z itself outside N[v]. Thus, with S=supp(z), w=|S| and k_v=|S∩N[v]|, we obtain

    1≤k_v≤w−56   at every vertex v.

The lower bound holds since Lz is nonzero at every vertex. No overlap coefficient test is needed.

## Global contradiction below 65

The graph has 3,250 vertices and every closed neighborhood has size 58. Thus Σ(k_v−1)=58w−3250. Any distinct support pair is counted in one closed neighborhood if nonadjacent and two if adjacent, by the Moore property. Hence

    binom(w,2) ≤ Σ binom(k_v,2) ≤ (w−56)(58w−3250)/2.

The cover bound w≥ceil(3250/58)=57 and this inequality rule out every w from 57 through 64. Indeed subtract w(w−1) from the product on the right: it is 57w²−6497w+182000, increasing on the integer interval 57 through 64 and still negative at 64 (value −336). The scaled columns themselves have weight 58. This proves the claimed gap.

The same argument works for the degree-7 Hoffman–Singleton graph modulo five, where L²=J and the outside-kernel quota is 6. It rules out other image weights below 10 there: the paired coefficient bound yields kernel weight at least 10 when the degree is 7, and noncolumn words with nonzero readout require w(w−1)≤(w−6)(8w−50), false for 7≤w≤9. These are code constraints, not a nonexistence proof for Moore-57.
