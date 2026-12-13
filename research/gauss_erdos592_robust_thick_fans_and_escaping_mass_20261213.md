# Erdős #592: robust thick fans with local extinction

This is a necessary-condition theorem for a negative coloring in the marked two-factor model of [Erdős #592](https://www.erdosproblems.com/592). It sharpens [Waller's bounded-wing criterion](https://github.com/eliottcassidy2000/math/blob/eb7b8731ee4353e0877327341f9374b09140042f/research/erdos592-bounded-wing-ordinal-expansion-barrier.md), combined with the [bounded-target anchor principle](https://github.com/eliottcassidy2000/math/blob/9b42666ddb5ed1e7c4b2d8fa75246897b64558f7/research/erdos592_bounded_to_small_profiles_and_sparse_red_wings_20261213.md). It does not prove that the new necessary structure is impossible.

Let β be countably infinite and additively indecomposable, α=ω^β, and let both marked coordinate position sets have order type β. A set of labels is *small* if its type is less than α, and *co-small* if its complement is small. These terms refer to ordinal type, not cardinality. Small sets are closed under finite union (finite indivisibility of powers of ω). Consider a triangle-free blue graph on the actual interleaved coefficient tapes, assume it has no red copy of α, and write W_x for the graph on the equality fiber and P_(x,x′) for the directed forward response.

## Robust fan at full type in every full first subhost

For a full-type first subhost X′, x∈X′ and a bounded-support red wing B in W_x, write
`F_(X′)(x,B)={x′∈X′: x′>x and ot(P_(x,x′)[B])=α}`.
Under the negative-coloring hypothesis, in every X′ there are full type many x with the following robustness property:

> There exist a co-small second-coordinate subhost Z_x and γ_x<β such that **every** bounded-support W_x-independent B⊂ Z_x of order type at least ω^γ_x gives a full-type set F_(X′)(x,B).

Quantification over all wings in a co-small subhost is essential. The proof is by a complementary construction. Call x good if for every co-small Z and every γ<β, some bounded independent wing of rank at least ω^γ can be chosen in Z with F_(X′)(x,B) small. If the good set has full type, grow a red copy as follows. At every stage choose a new good first label, larger than the old labels and outside the finitely many small fan sets of the old wings. Delete their finitely many small forward images in Y at this new label. Also delete all second labels whose greatest support position is below a cutoff dominating all old supports and the new first label. These two deletions are small, so the remaining Z is co-small. The good-label condition gives the next bounded red wing with another small fan. Demand ranks cofinal in β.

Each new wing orders after every earlier wing in the original combined order because its largest second support exceeds every old support. The whole union is red, and sums to α, contradiction. Thus the good set is small, and its robust complement has full type. In the support step we deleted the labels whose *entire* support is low; the remaining labels need not be zero in all low positions. Requiring all low digits to vanish would in general not leave a co-small set.

For use below, each co-small Z supplies bounded W_x-independent wings of arbitrarily large rank. If it has a full independent set, trim an initial power-type piece. Otherwise its blue neighborhoods have unbounded order types below α: a uniform bound can be raised to L=ω^δ<α, then L·α=α partitions Z into α many L-slots. Enumerate those slots countably and choose one representative per slot avoiding finitely many old neighborhoods, which cannot fill an L-slot by finite indivisibility. This would give a full independent set. From an unbounded family choose a large neighborhood, which is independent, and take a proper initial power-type piece; its next point bounds the support.

## Escaping mass on nested full-type fans

For a fixed x, a fixed y in its second fiber and a bounded global position cutoff s, the first labels x′ with some neighbor (x′,z) of (x,y) having support of z below s form a small set. If their first projection had full type, delete the first coordinates below s from the projection. The surviving high-coordinate projection must still have full type: each low-prefix fiber has order type ≤ω^s, and ω^s·λ<α for λ<α since β is additively indecomposable. Choose one such blue neighbor over each distinct high projection. They form a red copy of α (all are neighbors of one vertex, and their actual order is determined by the high first positions). This is impossible.

Now enumerate all second labels as y_0,y_1,… and choose an increasing sequence of ordinal support cutoffs s_j cofinal in β. Start in any full-type first X0. Choose at stage j a robust first label x_j for its current full-type X_j, and choose a qualifying bounded independent wing B_j in its co-small Z_(x_j), placing every greatest support above the supports used already if desired. Keep only the full-type successors in F_(X_j)(x_j,B_j). From that set also remove, for all i≤j and all l≤j, the small sets of first labels with a blue edge from (x_i,y_l) into a second label of support below s_j. This finite removal leaves a full-type X_(j+1).

Thus there are increasing x_j and bounded, equality-red B_i such that for each i:
* for **every** later j, the forward blue image of the fixed B_i on x_j has full order type;
* nevertheless, the functions P_(x_i,x_j) converge pointwise to the zero profile as j increases. Even a fixed finite list of source labels, paired with an entire fixed bounded-support range of target labels, sees eventual zero.

This is not just an infinite antichain of profile names or the existence of one expanding pair. A negative model must implement persistent full-order expansion from fixed bounded wings while all prescribed low-target observations disappear along nested full-type subhosts. The quantifiers are deliberately asymmetric: no claim of backwards extinction is made, and the source wing is bounded in ordinal support, not finite. Detecting such escape from the geometry of a general Darby-style coloring remains an open step.
