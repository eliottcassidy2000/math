# A collar-matrix proof of the exact 4/3 stretch (no enumeration)

The [previous all-depth theorem](https://github.com/eliottcassidy2000/math/blob/740dc0726c4944a920f20ba066017f926caa37e1/research/golden-geodesic-unrestricted-linear-distortion-every-depth.md) used finite marked selector counts and a finite two-stage schedule. The 4/3 constant admits an analytic explanation: an exact quadratic identity forces the lower bound, and paired directed collars give the upper bound by flow conservation. The same upper construction works on any cubic graph equipped with a perfect matching. These are binary cycle registers, not statements about unknown Moore graphs or matrix-multiplication complexity.

## 1. Four matrix cells, one unavoidable mixed term

At a cubic collar the incident bridge readings are (x,y,x+y). An even bridge word active at that vertex uses exactly two routes. In the six-ring convention an inactive vertex has shortest choice m=0, and an active one has shortest choice m=1. Its local decision is thus

    m*(x,y)=x+y+xy  over F₂.

A linear collar can keep the two one-axis readings but cannot remove the mixed term. If M is the 2×2 table of a Boolean response, with rows x and columns y, put D=[[1,0],[1,1]]. The lower-right entry of D M Dᵗ is f00+f01+f10+f11, the Boolean mixed difference. It is exactly 1 for the ideal shortest collar and 0 for every affine collar. This is small left/right matrix multiplication *on the four physical reads*, not a count of all matrices or an identification with the older 9/4 rank ratio. The [March tiling-square packing](https://github.com/eliottcassidy2000/math/blob/e5b53d4cdac0b9d702c65c38f382ecffd22dfc18/04-computation/tiling_square_s325.py) puts three entries on a lower-plus-diagonal staircase and one on the upper staircase. Here the missing mixed difference genuinely reads both staircases; two separately linearized halves do not preserve it.

In fact the 2×2 table is exactly the March size-4/size-3 pair of tilings: three named bits below/on the diagonal and one above. Exactly eight of its 16 possible tables are affine; the fourth finite difference is the missing parity. Because the activity indicator is unchanged by any relabeling of the three nonzero phases, its mixed obstruction survives all six changes of binary port basis (GL₂(F₂)≅S₃). The product xy is also the single-middle-port case of the [December intrinsic two-tiling product](https://github.com/eliottcassidy2000/math/blob/ab014b69067e413f5c763086cc79a491d05b814c/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md): keeping the common contraction address is what turns two separate port bits into a joint read. The same pair of bits, if unmarked independently, need not represent the same product. Neither this scalar gate nor the 2×2 finite-difference read is a fast general matrix-multiplication algorithm.

A nonzero local linear rule m selects one incident edge; the extra charge is one (two actual edges) exactly when that edge is the omitted edge of an active vertex. Choosing m=0 is dominated by this choice. In degree two the collar has only a single free bit, both ports agree and the shortest square route can be chosen linearly. Thus a degree-two Moore cycle has no excess at all in this model. The cubic Petersen is the first Moore example with the two-free-bit collar and this mixed difference. Higher-degree Moore graphs are not classified by the calculation.

## 2. The lower bound is a contraction of named incidence matrices

Write Petersen as KG(5,2). Each edge joins two disjoint pairs, leaving one of five label colors unused. A linear rule on its ten vertices marks one outgoing incidence per vertex. For an edge e=uv, let m_e∈{0,1,2} be the number of marks along it; let a_u be the indegree of marks at u, and b_l the number of marks whose unused label is l. Let d be the number of doubly marked edges.

For each edge e of color l, delete its two endpoints, and discard the two remaining edges of color l. The result is an 8-cycle X_e. One labeled check suffices by S₅ symmetry: deleting 01 and 23 leaves the cycle 02–14–03–24–13–04–12–34–02, with the unused-label-4 companions 02–13 and 03–12 discarded. The omitted incidence at an active vertex is either its edge to one of the removed endpoints, or one of those two same-color companions. Therefore its total charge is

    C_e = a_u + a_v + b_l − 2m_e.

This is a literal vertex–edge incidence contraction plus a label–edge incidence contraction and a named diagonal correction. A double mark must be removed twice, since it enters both channels. This is the same kind of bookkeeping as the older [signed reflected collar](https://github.com/eliottcassidy2000/math/blob/dcd84d6515b7418e5f23250e16bad38af1eb60fb/05-knowledge/results/chanpak_free_seam_second_move_20261117/collars/PROOF.md): the two aggregate reads are not a substitute for the same marked seam read.

The two exact identities are

    Σ_e C_e = 40,
    Σ_e C_e² = 120 + 8d.

Here are all cancellations in the squared identity. Define s_l=Σ_(u contains l) a_u. Each label appears in four source pairs, and every mark divides the five labels into source pair, destination pair and unused label, so s_l+b_l=6. A color class is a three-edge matching covering all six pairs not containing its color. Consequently Σ_(e color l)(a_u+a_v)=10−s_l. Also Σ_e(a_u+a_v)m_e=10+Σ_u a_u² and Σ m_e²=10+2d. Expanding the square gives

    Σ C_e²
      = 200 − Σ a_u² + 2Σ_(uv∈E) a_u a_v − Σ_l(b_l²+2b_l s_l) + 8d.

Finally Σ_l s_l²=100+Σ_u a_u²−2Σ_(uv∈E)a_u a_v, since two distinct label pairs intersect iff they are nonadjacent in Petersen. Substitute b_l+s_l=6. This proves the identity without testing selectors.

If every C_e≤3, then Σ C_e²≤3Σ C_e=120, and the inequality is strict since Σ C_e=40 is not divisible by three (equality would require every C_e to be 0 or 3). Thus some marked 8-cycle pays C_e≥4. On that word the lift has at least 24+8=32 edges, proving stretch at least 4/3 for every locally linear section. For unrestricted linear sections, the four pentagons avoiding one vertex given in the [previous proof](https://github.com/eliottcassidy2000/math/blob/740dc0726c4944a920f20ba066017f926caa37e1/research/golden-geodesic-unrestricted-linear-distortion-every-depth.md) span the inactive subspace (their four masks are directly independent). A nonlocal collar lights a full extra ring on one of those pentagons, costing 21 instead of 15, so cannot improve 4/3. Projection to the first level passes this lower bound through every later refinement.

## 3. The two-stage schedule is simply forward, then matching

Choose a perfect matching M₀ of the cubic graph and orient each cycle of its complementary 2-factor. At an active vertex the omitted edge is either forward, backward, or matching. Let the three counts be C_+, C_−, C_M. Along each directed collar the selected edges have equal total incoming and outgoing incidences, so

    C_+ = C_−,    hence 2 C_+ + C_M = |x|.

At the first stage charge the forward omission. The first lifted weight is 3|x|+2C_+=4|x|−C_M. Exactly one rank-two port remains hot per original vertex; the other ports' phase images are rank at most one. On the hot chain charge the preimage of the **matching** omission thereafter. These are the named meaning of the two optimal mark lists, rather than an unexplained finite lookup. If w_j denotes physical support after the j-th step, the marked transfer for j≥1 is

    (w_(j+1), C_M)ᵗ = [[3,2],[0,1]] (w_j,C_M)ᵗ,
    w_r = 4·3^(r−1)|x| − C_M.

The transfer diagonalizes in the coordinate w+C_M, while C_M is retained as a separate mark. This exact multiplication law explains why the stretch does not multiply: the penalty is tracked as a carried coordinate, not folded into the next stage's scalar worst case. On Petersen another perfect matching gives an alternating cycle with M₀, so C_M=0 occurs and the upper bound is attained. The previous 24 optimal first-stage rules are exactly the six Petersen perfect matchings times the four orientations of their two complementary pentagons (the previous census shows exhaustiveness).

The [9/4 wedge observer](https://github.com/eliottcassidy2000/math/blob/250105616eb774bcfb25c0097d655303785cad3e/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/THIRTY_NINE_AND_PSEUDODOUBLING.md) counts ranks for a different, characteristic-sensitive observation operator. Here the finite-difference matrix exposes the precise mixed bit and the triangular transfer composes its marked price. The [closed Moore/Petersen intersection work](https://github.com/eliottcassidy2000/math/blob/f773340dc6ffcbf85b313f4b600547b1089d78ae/research/moore-petersen-completion-closed-intersections.md) likewise separates a cycle from its named attachments, but its higher-degree completion deficits are not implied by this register identity.
