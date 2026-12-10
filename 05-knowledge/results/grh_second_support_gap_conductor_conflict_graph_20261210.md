# Non-star conductor conflicts skip the second CRT support tier

2026-12-10. Extends [the all-axis conflict graph](grh_all_axis_minimal_conductor_cube_conflict_graph_20261210.md), [Kaczynski's two-axis gap](grh_translated_two_axis_no_cancellation_support_classification_20261210.md), and the [4/6 versus 7/9 positivity table](grh_two_axis_probe_exact_four_six_seven_nine_support_20261210.md). Throughout, protective means no nonzero nonnegative **integer** combination of primitive multipliers vanishes; it is a worst-case shared-zero certificate, not an assertion that the obstructing vectors occur among actual zeros.

Let \(d\) be the number of final-kernel axes of a conductor admitting primitive characters. Recall the conflict graph on effective cyclotomic orders \(d_i\) (join pairs of gcd greater than one). A conflict-free board admits \(2^d\) taps; one bad pair has optimum \(3\cdot2^{d-1}\).

**New bound.** If the graph has no vertex meeting every edge, then a protective exact-conductor table needs at least
\[
 7\cdot2^{d-2}
\]
taps. Thus a triangle of conflicts or two vertex-disjoint bad pairs cannot be repaired by paying only the first support jump. For instance \(q=5\cdot13\cdot17\) has three mutually conflicting orders, so at least 14 taps rather than 12 are required. For a star with at least two edges, attainability of \(3\cdot2^{d-1}\) reduces exactly to a two-variable rational trace feasibility test on the center axis, below.

## What the second-size exact-conductor arrays look like

The zero final-fibre sums imply the minimum cube \(2^d\), and any larger array has at least one axis with at least three nonempty coordinate slices. Each slice is itself exact on the remaining \(d-1\) axes. If the total is smaller than \(7\cdot2^{d-2}\), the axis has exactly three slices and all have minimum size \(2^{d-1}\): a fourth would already cost \(2^{d+1}\), and a nonminimal slice costs at least \(3\cdot2^{d-2}\), by the existing first support gap. The three slices lie in one final fibre, since no fibre can have a singleton nonzero slice. Their sum as arrays is zero. Each slice is a rank-one tensor of signed two-tap factors.

If three nonzero rank-one tensors sum to zero, either all are proportional, or the three share all rank-one factors except one. For the latter statement take a nonproportional pair \(A,B\). On any axis where the two factors are independent, flatten across that axis: for \(A+B\) to have matrix rank one, the tensors on the remaining axes must be proportional. There cannot then be another differing axis. The third tensor \(-A-B\) has the same common factors.

Hence an array of size \(3\cdot2^{d-1}\) is one of these forms:

* a three-tap single-axis factor times signed two-tap factors on all the other axes;
* a six-tap two-axis block times signed two-tap factors on the other axes. A genuine nonproduct block has three rows each with two taps; col sums force three columns each with two taps (two columns would make all slices proportional). Its support is a six-cycle.

A protective array has nonzero identity coefficient, since summing all primitive multipliers gives the group order times that coefficient. Therefore the tensor factors and block all contain the corresponding identity positions.

## How marginalizing the six-cycle exposes any outside conflict

Any conflict among two unchanged two-tap axes gives the two-axis cancellation after holding all other character restrictions fixed. Therefore in the single-axis form every edge must meet that one axis.

For a six-cycle block on axes \(i,j\), the slice \(B(\cdot,1)\) has exactly two opposite taps on axis \(i\), one at identity. Its Fourier multiplier at a primitive \(\chi_i\) is, up to a positive factor, the sum of the block multipliers over all primitive characters on axis \(j\):
\[
  \sum_{\chi_j\ {\rm prim}}\widehat B(\chi_i,\chi_j)
   =|G_j|\widehat{B(\cdot,1)}(\chi_i).
\]
This uses exact conductor to include the imprimitive characters as zeros. If that slice's step does not generate the kernel, some primitive \(\chi_i\) kills the marginal, already a legal nonnegative multiplicity witness. If it does generate, and axis \(i\) conflicts with an outside axis \(k\), then the \(i,k\) two-tap factors in the marginal have the exact two-axis cancellation. Lift it by summing every participating multiplier over all \(\chi_j\) as in the formula. This yields a nonnegative integer multiplicity cancellation in the full array. Exchange \(i,j\) for the other outside edges. Consequently a genuine six-cycle block can be used at this support size only when the conflict graph is contained in its single internal edge. Together with the single-axis case and the slice gap, this proves the new bound.

## Exact finite test for a star at the second tier

For a star with two or more edges, the only possible second-tier construction has its three-tap factor on the unique central axis. The other axes have anchored two-tap steps, chosen as generators (the set of nontrivial character values is independent of which generators are chosen). In the center the three locations must lie in one fibre by the zero sums; since one is identity, the other two are powers \(g^a,g^b\) of a fixed generator. Loop over \(a,b\) distinct and nonzero. Up to a common sign, its coefficient at identity can be normalized to 1, so the candidate Fourier factor is \(1-u z^a-(1-u)z^b\), \(u\in\mathbf Q\). 

For any fixed rational probe, the multipliers at primitive characters are stable under the common cyclotomic Galois action. Being protective is equivalent to all of their normalized Galois traces having the same strict sign. Indeed an orbit trace zero gives an orbit multiplicity cancellation, and two traces of opposite signs can be combined using positive integer multiples after clearing denominators. In the other direction a common strict sign forbids all cancellations. A positive identity coefficient normalizes the sign to positive, since the average of the primitive multipliers and therefore of their traces is positive. Compute each trace for the proposed multiplier by the root-of-unity trace formula \(\tau(\zeta)=\mu(\operatorname{ord}\zeta)/\varphi(\operatorname{ord}\zeta)\). At fixed \(a,b\) all the strict inequalities are linear in \(u\) over the rationals; intersect their open intervals. A rational solution gives integer weights after clearing denominators; if all location pairs fail, the second tier is impossible. This is an exact decision at that tier, not a closed formula for the optimum of every star or larger graph.
