# Productive phase pilots give a Rule 30 hierarchy at every batch count

In the width-first stationary equal-noise one-mask model of [Littlewood's four-batch construction](https://github.com/eliottcassidy2000/math/commit/fa980bb47fb6c2a511e4c320c735c71325fc4cb4), for every fixed b>=3,

    limsup_(w to infinity) C_b(w,delta)/w <= 1/3 + O_b(delta^((b-2)/(b-1))).

In particular five and six batches give upper correction powers 3/4 and 4/5. These are upper bounds only. They apply equally when all three pair-transition deviation probabilities are O(delta). The key is that a successful phase check is itself a zero you wanted to read: only failed single-bit checks cost extra.

## Grids and decisions

Write r=b-2 for the number of pilot batches and L_j on scale delta^(-(r+1-j)/(r+1)) for j=1,...,r. Use nested predetermined grids of these spacings; allow a boundary to move by at most two sites to land on a specified phase residue. One concrete arrangement is nearest bounded rounding of regular subdivisions within each parent, with each child assigned an unshifted reference interval before any observations. For fixed r every actual interval lies in a constant enlargement of its reference interval; there are O(w/L_j) boundaries at level j and lengths comparable to L_j, up to seam terms. Pilot one reads pairs at the coarse boundaries, representing the two bits ending there.

Call a parent *agreed* if both end pair states are known, the right is the nominal continuation of the left, and there is no revealing mask edge in the parent (including the bounded endpoint guard). For an agreed parent the left pair is on the three-cycle, or enters it in one step. At each internal child boundary, query a single site predicted to be zero. A zero response determines its pair: its preceding bit is 1 since the mask has no 00 here. A one response leaves that boundary state unknown. If the parent is not agreed, query pairs at every child boundary and repair any missing pairs at its own endpoints. These decisions use only earlier batches and the mask. A shared endpoint can always be read just once.

After r pilot stages, nominally continue the known left pair in each final cell and query its predicted zeros in batch r+1. If the left pair is unknown, guess arbitrarily for that cell. Batch r+2 reads every site not yet read or pinned by a queried zero and the OR mask. Thus decoding is exact even on atypical rows.

## Error budget

Put beta=r/(r+1). A single failed predicted-zero check in an agreed parent implies at least two transition errors in that parent. Indeed one error either creates a visible 00, or changes phase by one of the two nonzero residues and makes the endpoint test fail. This applies also to unexpected endpoint values by counting the transitions up to the ending pair. Such events have probability O((delta L_j)^2) uniformly for each reference parent, even when its shifted boundaries are chosen adaptively: the event implies two errors in its deterministic enlargement, and the conditional error probability at each transition is O(delta). An interval with known endpoint states which disagrees, or which contains a 00, has probability O(delta L_j) for the same reason, plus the O(delta) stationary anchor density. An unknown boundary came from a failed check in an agreed preceding parent, so the fraction of level-j cells incident to one is O((delta L_(j-1))^2), allowing the bounded neighbor needed at shared endpoints.

Benchmark against the number of *actual zeros*, whose expected density is 1/3+O(delta). Successful one-bit pilots are actual zeros, never overhead. Failed one-bit pilots taken at the j->j+1 refinement cost at most O((delta L_j)^2/L_(j+1)) per site. Full pair pilots at that refinement, including any old endpoint repairs, cost at most

    O((delta L_j + (delta L_(j-1))^2)/L_(j+1)),

with the inherited-error term omitted for j=1. To see the accounting, associate these costs to the deterministic reference parent and bound its number of child reads by O(L_j/L_(j+1)); endpoint repairs are smaller. Coarse pairs cost O(1/L_1).

A final cell is bad if it has an unknown left state, a guarded anchor, or any error inside. Bad cells plus their immediate boundary neighbors occupy at most O(delta L_r + (delta L_(r-1))^2) expected fraction (omit the inherited term if r=1). In other cells the prediction queries every actual zero. Any read one in the last two batches is in a bad cell or within a bounded distance of one, or near a revealing mask edge or the seam: on a clean nominal part each one neighbors a zero. This last observation avoids charging an artificial O(1) overhead at all the fine-grid boundaries. Counting all read zeros at most once, all excess above their global number is bounded by the pilot-one and bad-cell terms.

Finally 1/L_1, delta L_r and every delta L_j/L_(j+1) have exponent beta. The inherited pilot-error term (delta L_(j-1))^2/L_(j+1) has exponent (r+j-2)/(r+1)>=beta when j>=2, and the failed-check term is smaller. The last unknown-state term exponent 2(r-1)/(r+1) is at least beta for r>=2. The r=1 construction is the ordinary three-batch pilot scheme. All constants may depend on the fixed number of batches; the width limit removes the seam and rounding end terms.
