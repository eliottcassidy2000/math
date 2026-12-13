# Circular diamond windows: when winding restores the exact binary budget

Extend the [nonwrapping endpoint-graph result](https://github.com/eliottcassidy2000/abstract-structures/blob/2e7d244d81de235e4811daa7be080b8ef18b3033/abstract-concepts/diamond-prefix-wheel-block-lucas-budget.md) and the [single total theorem](https://github.com/eliottcassidy2000/math/commit/eddb06daf9f7831630d86ddddc511966c13e610d). Work on s cyclically ordered binary choices, with effective arithmetic modulus P>1 after dividing out the common raw branch shift. All paths are unsieved.

Use cuts 0 through s−1 around the circle. An oriented window edge i→j reads

    U_j−U_i+w_ij T (mod P),

where U_i is the prefix weight from cut 0, T the full lap weight, and w_ij=1 if that oriented window crosses the marked cut and 0 otherwise. Reverse traversal of a measurement in an algebraic sum subtracts its value; it does not mean remeasuring the complementary window. Let c be the number of components of this cut graph and let h be the gcd of the signed crossing sums of its cycles (h=0 if all vanish).

**If giant wheel modulus P does not divide h, the minimum added binary budget is exactly c−1.** No assumption that P is prime or that a cycle winds just once is needed. Indeed cycles supply hT modulo P, so T is known modulo P′=P/gcd(P,h)>1. Reduce each window modulo P′ and subtract its now known w_ij T. The measurements become ordinary differences of U_i. Take c−1 adjacent cut pairs that connect the component quotient and read the corresponding lift bits. For a pair crossing cut 0 subtract the full T contribution using the same rule. All U_i are then recovered mod P′ from U_0=0, and each individual lift bit is recovered exactly. This is a constructive upper bound using direct marked bits.

The matching lower bound holds for every circular window family, even with unreduced integer readouts. Choose arbitrary prefix *parities* constant on each component, with parity zero on the component of cut 0. Extend to the full-lap endpoint by zero. The consecutive differences of these bits form a binary space of dimension c−1 with even total parity; every observed cyclic interval meets its support in even cardinality. Given fewer than c−1 binary linear reads, take a nonzero kernel vector from this space, and mark its cyclically ordered support plus, minus, plus, minus, ... . Since support length is even, every contiguous cyclic subarc containing an even number of marked sites has signed sum zero. The two tapes made from positive and negative marks therefore give identical integer counts on every window and identical added binary reads.

Example: the three cyclic pair sums on three choices have one underlying component and cycle winding two. Over an odd modulus any P>1 the budget is zero, including P=9. More generally, if a winding gcd is only partly visible modulo a composite P, the reduced modulus P′ still suffices (a bit is determined by any nontrivial modulus). This is the sense in which actual winding replaces the fictitious loss from binary rank.

If P divides h this proof no longer determines the answer; the exact totals may still retain nonlinear information even when the cycle equation loses the lap. This is not a claim about physically admissible prime paths nor that arbitrary sets of marked coordinates can each be replaced by one unmodified Lucas cut.
