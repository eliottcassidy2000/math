# Three spare halving periods: one adaptive read, or every other fixed boundary

**Proved finite-history readout, on both signed Collatz rails.** This turns the [three-period cancellation](./collatz-checkpoint-two-excess-periods-and-three-period-cancellation.md) into a precise placement problem. It differs from the [variable-macro order obstruction](./collatz-neutral-period-interior-order-read-optimum.md): here the total clock and original hop classes are supplied, and exactly three full periods are redistributed.

## Setup and result

Fix E≥2, r≥3, P=2·3^(E−1), positive representatives a_i≤P, and the odd-hop maps x_i=(3x_(i−1)+s)/2^k_i, where k_i=a_i+Pb_i, b_i≥0 and sum b_i=3. The start and terminal receipts mod 3^H are supplied. Additional queries are mod 3^H at *named odd-hop boundaries*, not readings of elapsed clock or integer height. Put V_2=7 and V_E=2E+2 for E≥3.

For E+r−1≤H≤V_E, the sharp uniform worst-case costs beyond the two supplied receipts are:

- **Adaptive: one.** If the endpoint is ambiguous, it has just two possible schedules. Compute them and choose a separating boundary as described below.
- **Fixed: floor((r−1)/2).** More precisely, a fixed bank works uniformly iff it hits at least one internal boundary of every consecutive three-hop block. Equivalently, no more than two hops fit between consecutive sampled boundaries. The even-position bank achieves this using only E+2 trits per interior read, though the terminal cap is H.

In a particular instance either cost can be smaller, e.g. when the terminal receipt is already injective. Sharpness is uniform and already holds with all a_i=P/2 and the start in the persistent zero-mark class of 4x+s modulo 3^E. Sufficiency and the adaptive fiber bound require only H≥E+r−1. The [independent adaptive proof and disjoint-triple lower bound](./collatz-three-spare-period-alias-forces-multiple-interior-checkpoints.md) also work with a weaker initial receipt. The increment here is the exact fixed criterion and matching upper bound, not the one-read adaptive result.

## Why endpoint ambiguity is at most binary

For two schedules, let ℓ be their latest different load position. Their total duration is the same, so the forward carry difference at index i weighs the difference of scaled prefix powers by 3^(r−1−i). At i=ℓ−1 the difference has valuation E+r−ℓ+v_3(b_ℓ−b′_ℓ). If the magnitude of this load difference is ≤2, the valuation is exactly E+r−ℓ, uniquely least. The unknown part of the input contributes only multiples of 3^(H+r). Thus an endpoint collision at H≥E+r−1 requires one schedule to have all three loads at ℓ and the other to place all three strictly before ℓ.

Moving all three from j to ℓ with j<ℓ produces carry difference of exact valuation E+r−ℓ+1: all unequal prefix terms have excess difference three, and the latest is uniquely least. Thus the only possible collision of two single-site schedules is positions 1 and 2, at H=E+r−1. Its fiber cannot include a multi-site schedule since such a schedule would have to put all loads strictly before position 2. Two multi-site schedules cannot collide. Thus every other two-element fiber has one single-site and one multi-site schedule, with the single site later than the whole other support. Their first occupied positions differ by at least two.

## Reading a boundary between those first positions

At a supplied boundary t≥1 before the later first position, one schedule has put no periods into its prefix and the other has put between one and three. Their prefix durations are not necessarily equal, so use the *backward-weighted* formula (rather than wrongly dropping the input slope):

    x_t = 3^t 2^(-S_t) x_0 + s Σ_(i=1)^t 3^(t−i) 2^(-(S_t−S_(i−1))).

Here S_i is the sum of the first i exact halving counts of that schedule, with S_0=0. Let j≤t be the last occupied site of the nonempty prefix. If its load is one or two, the summand at i=j is uniquely least in the difference, with valuation E+t−j. If the load is three, it is the only occupied site and the valuations of the nonzero summand differences are E+t−i+1 for i≤j. The input term has strictly higher valuation in both cases: at least E+t in the first, E+t+1 in the second. For the multi-site schedule, the case of a load of three at j cannot occur. Consequently every boundary between the first occupied sites distinguishes at valuation at most E+t−1≤E+r−2. A term with the same initial residue uses the arbitrary common representative mod 3^H; the unknown part cannot affect the reported residue.

For the exceptional single-site pair (positions 1 and 2), either boundary 1 or 2 works: the difference has valuation E+1 directly after hop 1 by the inverse dyadic factors, and the same valuation after hop 2 by the equal-duration two-hop carry. Both are strictly below H. Thus an adaptive reader needs just one, and any fixed bank hitting every pair of consecutive internal boundaries works. It either hits the interval between the first occupied positions of a multi-site pair or hits the exceptional pair of boundaries 1 and 2. For the even-position bank, its first eligible cut after the split schedule first puts in a load is at that very boundary or one later. Thus t−j≤1 in the valuation formula, and E+2 trits suffice at that cut. Boundary 2 also separates the exceptional pair at that precision. The adaptive statement assumes earlier checkpoints can be retrieved after reading the endpoint; it is not an online streaming guarantee.

## Why a fixed bank cannot miss a three-hop block

In any three consecutive positions replace the loads (1,2,0) by (0,0,3), all other loads zero, and take all representatives a_i=q=P/2. This is the proven local collision with carry difference of valuation V_E. The common prefix can formally use the same input mod 3^H; actual starts in that class exist independently for both schedules by the named dyadic cylinders and CRT. The local exit agrees mod 3^H when H≤V_E. All earlier and later boundary receipts agree: the earlier words coincide, and the common suffix preserves the exit congruence. Duration and supplied low classes are identical. Only the two strictly internal boundaries can distinguish the pair. Since this construction works at every position, the fixed bank must cover every edge of the path on the r−1 candidate boundaries. Disjoint pairs give the lower bound floor((r−1)/2), attained at every other position.

A direct modular replay checked 168 combinations with E=2,…,6, r≤9, all H in range, and both a uniform and a varying representative vector. It checked 946 fixed banks in a pruning search for the minimum. The uniform vector attains the bound throughout.

The [distinct physical checkpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6735926582ff964d34082622584c4123938fa1ea/abstract-concepts/collatz-distinct-physical-checkpoint-fault-cost.md) motivates separating the observation set from its placement. Unlike its fault model, this gap appears even with perfectly truthful reads; it is caused by the endpoint restricting the ambiguity to one movable pair. The positional proof follows the finite affine identities behind [Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), §1. A physical mark that locates the distinguishing boundary without having to list candidate words would be stronger than the adaptive oracle here. There is no claim that a positive orbit supplies this marked three-period family.
