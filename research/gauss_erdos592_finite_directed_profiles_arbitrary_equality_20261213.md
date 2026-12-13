# Erdős #592: finite directed profiles suffice even with arbitrary equality graphs

This removes the final equality-family hypothesis in the [finite directed-profile theorem](https://github.com/eliottcassidy2000/math/blob/abc2b2ea5a3f073495ae52dfab19ba19b7d87f3e/research/gauss_erdos592_all_finite_directed_profile_tensor_barrier_20261213.md), itself extending [Erdős's two-profile result](https://github.com/eliottcassidy2000/math/blob/07562b7e362157207305c8bc4d6cc2ccb47c799d/research/erdos592_two_off_diagonal_profile_tensor_barrier_20261213.md). It remains a theorem for a restricted model of the open [Erdős #592](https://www.erdosproblems.com/592).

Let β be countably infinite and additively indecomposable, α=ω^β, and split the ordinal positions into two marked sets of full type β. An undirected triangle-free graph on the combined tapes induces, for each first-coordinate pair x<x′, an ordered second-coordinate function P_(x,x′)(y,z). Suppose only finitely many such functions occur. No equality profiles are restricted: the triangle-free graphs W_x on the fibers with first coordinate x can all differ. Then there is a red copy of α.

## Mark incidence rather than equality

For x, mark two subsets of the finite profile alphabet:
* L(x) consists of the P realized on x<x′ with x as the smaller endpoint;
* R(x) consists of the P realized on x′<x with x as the larger endpoint.

Compute these masks on the original X, before thinning. A finite partition of α into these ordered pairs of masks yields a full-type X0 with constant L and R. **Partners witnessing a mask need not lie in X0.** For any profile P actually realized by a pair in X0, every vertex of X0 has a witness at its larger side and another at its smaller side. This is true because P belongs to the common L and R, witnessed initially by the two endpoints of an edge realizing P in X0.

Let V be the loopless union on Y of the two directions of all nonzero profile functions realized on pairs in X0. For every x in X0 and every y, each incoming or outgoing P-neighborhood of y is W_x-independent:
* If P(y,z)=P(y,z′)=1, put x at the larger endpoint, using the partner furnished by R(x). A W_x-edge zz′ would close a blue triangle.
* If P(z,y)=P(z′,y)=1, put x at the smaller endpoint, using L(x).

Consequently each neighborhood in V has a finite cover by sets simultaneously independent in **all** the possibly different equality graphs W_x on X0. This replaces the old constant-W thinning exactly. It is enough to mark incident profile types, not retain full local equality information.

## Complete assembly

Choose a witness pair (y_P,z_P) at which each nonzero P realized in X0 equals one. For each residue-coordinate endpoint t thus used, the first fiber at t gives a blue triangle-free reference graph A_t on X0. If any has a full independent copy, we are done. Otherwise for every x0 the smaller neighbors of profile P are A_(y_P)-independent, and its larger neighbors of profile P are A_(z_P)-independent. A finite union of such subsets and an initial bounded segment cannot cover α. Successively choosing outside these unions gives an increasing sequence x_j whose cross profiles all vanish.

If V has a full independent copy in any high-support second subhost, form a monotone diagonal with the full type X0; it is red. Otherwise on each such high-support subhost the neighborhood order types of V are unbounded below α. For if all were below a power L=ω^γ<α, use L·α=α to split the subhost into α many L-slots; an independent representative from each can be picked by ordinary countable enumeration, avoiding finitely many smaller-neighborhood traces at each step. Finite indivisibility of ω^γ guarantees a new point in that slot.

Pick γ_j increasing cofinally in β. At stage j choose a high-support second subhost above the support of x_j and every earlier wing. Obtain a sufficiently large V-neighborhood in it, and then one incoming or outgoing P-piece with a bounded initial subwing Y_j of type ω^γ_j (first use the larger power ω^(γ_j+1) in the size test). The piece is independent in its actual W_(x_j), whether that graph matches any other equality graph or not. Remove the possible zero tape and choose the later support bound beyond the wing; the ordinal bound of a bounded wing bounds all its coefficient supports. The set union_j ({x_j}×Y_j) is red (within wings by the actual W_(x_j), across wings by the zero profile), and orders as sum_j ω^γ_j=α because the new second supports dominate all older points.

In particular every separately marked two-factor negative witness must have **infinitely many distinct ordered off-diagonal profiles on each factor**, even when it uses unlimited equality information. The same statement holds on any full-type first-factor subhost while keeping the other full position factor. This does not prove that an arbitrary negative coloring has a finite-profile projection; producing one or directly handling infinite response families remains open.
