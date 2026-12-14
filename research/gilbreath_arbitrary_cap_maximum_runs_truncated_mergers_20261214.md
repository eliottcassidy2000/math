# The Gilbreath top-cap merger rule works at every cap

Let the top tape lie in [0,M], for any real M>0. Rows are formed by adjacent absolute differences. Call a cell marked if it equals the *actual top cap* M. Its ancestor interval is [x,x+t]. We cover marked cells by top-anchored dependency triangles, with lattice-cell disjointness as in the [cap-two atlas note](https://github.com/eliottcassidy2000/abstract-structures/blob/4bb80d74920b1ac570b58cd68147e3ede947f0d5/abstract-concepts/gilbreath-cap-two-disjoint-cone-forced-even-runs.md). The threshold is M itself, not a fixed lesser color such as ≥2 at larger caps.

## A single intermediate ancestor certifies exclusion from the top color

A cell can equal M **only** when every top input in its interval belongs to {0,M}. Induct on depth. An output M requires parents 0 and M. The M-parent has only extreme inputs by induction. The other parent's interval has only one additional input, at an extreme end. Follow this input along its unique outer edge of the sibling cone. At every step the adjacent box is supported wholly in the binary-extreme part and hence has value 0 or M. The extreme-edge values therefore alternate by operations y→y or y→M−y. An intermediate input remains intermediate, contradicting the sibling output 0. Conversely, on an extreme-only interval, division by M turns the rule into XOR; a marked apex is exactly a one in the binary Pascal stencil. Thus no reduction mod 2 of the original heights is needed.

This proof works for even and odd integer caps and for noninteger heights. It also gives a forward cone in which the cap has already decreased: every interval containing a known intermediate top input has value strictly below M (≤M−1 for integer inputs).

## Exact finite-horizon merge clock

Inside a maximal {0,M} run, mark the cuts s where the two consecutive top bits differ. Index a cut c by its left top site. The earliest depth of a marked cell crossing c is
$$
 1+\min_s |c-s|,
$$
with infinity if there is no transition. Indeed a shorter crossing interval is constant. At the first possible radius one can choose an interval containing the nearest transition whose only bit of the opposite color is its extreme, which toggles the binary Pascal output. This is also an explicit witness location.

Through depth T≥1, the active cuts are exactly the union of the radius-(T−1) cut intervals around all transitions, clipped to the extreme run. Join top sites across active cuts, and attach one dependency triangle to each connected cluster. An isolated M site gets its singleton; an isolated unmarked site requires none. This is the canonical minimum disjoint cover: a crossed cut must lie inside one cover piece and overlapping witness intervals cannot go in separate triangles. Conversely each actual marked interval uses only active cuts and is contained in the indicated piece. Two consecutive transitions at gap d merge their components at the exact time ceil((d+1)/2). This timestamps the merger separately from the color of its final apex.

For a strict slope wedge x>ct with c>0, a computed cluster [L,R] fits if and only if L>c(R−L), because its apex is its leftmost and deepest point. Test only the clusters and the marked singletons. As T→∞ every varying extreme run becomes one component; a varying infinite run admits no disjoint cover by finite triangles even if the maximum color stops appearing after a finite depth.

## An independent clock for when the top cap disappears

In a finite extreme run of length ell, write its normalized bits a_j and their binary Newton coefficients
$$
 b_i=\bigoplus_{j\subseteq i}a_j\qquad(0\le i<\ell).
$$
Here j⊆i means a submask; b_i is the leftmost entry of row i of that run. After t differences, the remaining Newton coefficients are b_t,b_(t+1),...,b_(ell−1): this follows from the binomial inversion of the finite Newton expansion, or from reading its left edge further down. A row is zero exactly when all its Newton coefficients are zero. Therefore the final depth with a marked cell in the run is precisely the greatest i with b_i=1, and the global lifetime is the maximum over all extreme runs. An ordinary Boolean subset-zeta pass with zero padding to the next power of two obtains the lifetime for a finite tape in O(n log n). Nearest-transition scans give the depth-T cover in O(n).

For an infinite extreme tail, a uniformly finite lifetime is equivalent to having a period that is a power of two. If D^t kills the binary tape, take 2^k≥t and use (1+shift)^(2^k)=1+shift^(2^k); conversely that identity kills a tape of period 2^k after at most that many steps. For instance an alternating infinite extreme tape loses every marked cell after depth one, yet its marked depth-one cones already overlap successively and cannot be disjointly covered by finite triangles. Lifetime and geometric merging genuinely need different reads.

For finite tapes, this supplies a top-cap peeling rule: jump to the row immediately after the recorded last maximum, at which the next cap is smaller. It does not compute the lower heights in that row, and it does not supply a bounded frontier on the actual prime-gap tape. In particular it is not a proof of Gilbreath.

## Quantitative high-band guard, not just strict exclusion

For an interval containing intermediate values put
$$
 \delta=\min_{0<a_j<M}\min(a_j,M-a_j).
$$
Its apex is always at most **M−δ**. More generally, this holds for every affected cone if all intermediate entries on the tape lie in [δ,M−δ]. Induct on depth. If both parents have intermediate ancestors, they are both in [0,M−δ] and so is their difference. If exactly one parent has an intermediate ancestor, its interval differs by a single extreme top address from the other parent's interval; the intermediate must lie at that one end. The boundary recurrence reads only x or M−x, in [δ,M−δ]. The other parent is 0 or M, so their difference is again in [δ,M−δ]. At depth zero the bound is the given hypothesis. This handles any number of intermediate entries without amplifying perturbations by binomial coefficients.

Consequently every cell *strictly above* M−δ is already classified by the maximum-run merger rule. The strict cut is optimal: for the top word (0,M−δ) with 0<δ≤M/2 and an ambient cap M, the first difference equals M−δ despite the intermediate ancestor. Append an M outside its interval if the cap is required to be attained on the tape.
