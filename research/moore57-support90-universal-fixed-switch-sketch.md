# A fixed ten-bit sketch for every packet rectangle switch

Conditional on the degree-57 Moore graph's 90-support equality layout. This is a sketch of the pooled grid, not a Moore completion or an existence test.

Let N+, N− be the two 45-by-90 named anchor-incidence matrices, X the cross-packet matrix, and K=N+ X N−^T the pooled grid. Each anchor occurs in exactly ten blocks and the 90 blocks on either shore are distinct. These are the [neighborhood law](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md) and the no-four-cycle constraint. The [degree-aware pivot patch](https://github.com/eliottcassidy2000/abstract-structures/blob/49a1913eca432715231def4c119ea7e641913b35/abstract-concepts/moore57-support90-degree-aware-pivot-patch.md) uses one raw grid count once the erased rectangle is named. Here the whole sketch is fixed **before** it is named.

## A deterministic separating hash on each shore

Order the anchors. Assign a weight in any field F of size greater than 800 to each anchor, in that order. For each pair of distinct blocks, assign its collision constraint to the last anchor in their symmetric difference. At an anchor i, the coefficient of its weight in each assigned constraint is +1 or −1, so exactly one value is forbidden by that constraint after earlier weights have been set. At most 10·80=800 pairs have i in their symmetric difference, and hence at most 800 constraints are assigned to i. Choose any nonforbidden field element. This produces distinct sums for all 90 blocks. The proof works in characteristic two without change. On a bank of m distinct blocks, more generally the same construction works for field size greater than max_i d_i(m−d_i), where d_i is the number containing anchor i.

## The fixed sketch

Let u and v be the two resulting anchor-weight vectors. Record only the single field element z=u^T K v. A unit degree-preserving rectangle switch changes X by ±(e_i−e_j)(e_s−e_t)^T, so it changes z by the product of two nonzero differences of block sums, up to sign. Thus **every** binary rectangle switch is detected, whatever erased labels are revealed later. If the known data leave a single named rectangle parameter over F, dividing by that same product recovers it.

Take F=GF(2^10) to record ten bits, or GF(7^4) to record four mod-seven symbols. These are weighted pooled linear reads, **not** ten or four raw grid entries. The weights depend on the named anchor banks but do not depend on X or on erased packet labels. The test need not detect general higher-rank trades: their terms can cancel. Nor does an injective test on unit binary switches distinguish arbitrary fractional amplitudes using a finite field.

There is a field-independent counting floor on any fixed linear binary sketch guaranteed to detect all formal unit rectangle switches: fix one opposite-shore pair, and map every packet on the first shore to the sketch of its outer product with that pair difference. The 90 resulting codes must be distinct, since subtracting two codes is precisely a rectangle switch. Hence at least seven binary output coordinates are required for this formal test. This lower bound does not assert that all formal switches are realizable at a fixed actual packet adjacency.

This transports the named-anchor / one-pass hinge to a different model: a target-aware raw entry and a target-oblivious weighted hash solve different readout problems. The finite-field difference product is why both shores must keep their labels; summing either shore first would erase the switch.
