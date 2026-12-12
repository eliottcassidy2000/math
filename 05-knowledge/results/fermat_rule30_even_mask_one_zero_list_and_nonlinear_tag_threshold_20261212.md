# Rule 30: the one-zero received word closes many even-width nonlinear tag gaps

Proved for every even ring width w≥8. This complements [the all-pair linear checksum theorem](fermat_rule30_two_mask_every_pair_conflict_linear_checksum_20261212.md) and Weil's all-one received-word lower bound. It concerns one adversarial mask-bit error, with a trusted tag on the **original row**; the same lower bound applies to two erasures whose positions are known because the entire list is a pairwise conflict clique. It does not claim a general fixed-seed result.

Write D(x)=(x≪1) OR (x≪2) cyclically and M(x)=(A,B)=(D(x),D(x XOR D(x))). Label bit positions 0,...,w−1. Let R be the received pair with only first-layer position 2 zero, all others one. The list of distinct original rows within one mask error of R has exact size

    3w/2 - 2.

Thus the number of trusted arbitrary tag bits is at least ceil(log2(3w/2−2)); the generic upper bound ceil(log2(2w+2)) follows by the distinct-column checksum and a reserved tag for one alternating row. These meet whenever 3w/2−2 > 2^floor(log2(2w+1)). In particular width 14 is settled at five bits, and all sufficiently high even widths in each dyadic band, asymptotically the upper two-thirds of the even widths in that band, are settled. Width 12 is not settled by this certificate.

## Exact list at this received word

A zero at mask position j means the input to D has a zero pair at j−2,j−1. In the second layer this pair is in y=x XOR A; y is complement(x) except at the zero positions of A, at which y_i=x_i. A row is specified below by its 1 positions; a step-two range is empty if its start exceeds its end.

First allow the first mask to also be all ones (distance one, fixing the only zero of R), while the second remains all ones. Then x and complement(x) have no adjacent zeros, so precisely the two alternating rows occur.

For the other valid first-mask changes, the zero set must be {2,j}. These are all possible j and explicit rows; the second mask is all ones:

- j=1: even positions 2 through w−2.
- j odd, 3≤j≤w−1: even positions 2 through j−3, and odd positions j through w−1.
- j even, 6≤j≤w−2: position 2, odd positions 3 through j−3, position j, and odd positions j+1 through w−1.

To check the rows, on each step-two run x alternates. The only adjacent zero pairs occur at (0,1) and (j−2,j−1), including cyclic wrap for j=1. Any adjacent 11 pair is broken in y by retention of x_2 or x_j=1; at j=1 both those positions belong to the zero-run boundary and there is no 11 pair. Equivalently the direct identities follow by complementing all positions other than 2 and j in each displayed row. No other j is possible: j=0 would force x_{w−2}=x_{w−1}=0 in addition to x_0=x_1=0, giving an extra zero at 1; j=4 gives the consecutive four zeros x_0,...,x_3 and an extra zero at 3. There are w−3 admissible j.

For the rows with first mask exactly R's first layer, x_0=x_1=0 and x_2=x_{w−1}=1, and every other adjacent pair contains a 1. When B is all ones, the unique row has position 2 and the odds 3 through w−1: positions 3 through w−1 must alternate. When B has just one zero, it comes from an adjacent 11 pair of x inside positions 3 through w−1 (retention at position 2 prevents any other location). If the zero position in B is j, the 11 pair lies at j−2,j−1. Its right alternating suffix ends at x_{w−1}=1, forcing j even and 6≤j≤w−2. The required row is the even positions 2 through j−2 and the odd positions j−1 through w−1. This gives w/2−2 further rows.

Every listed mask except the all-one alternating mask has a unique input by the [two-mask inverse](https://github.com/eliottcassidy2000/math/blob/d9f83452f474ed0551fe89b31f549f1bf4f9353e/05-knowledge/results/hadamard_rule30_two_masks_exact_inverse_20261212.md). The count is 2+(w−3)+1+(w/2−2). Direct independent bitset replay checked 22,997 nonalternating witnesses through width 250.

For context, Weil's odd-width clique of 2w rows at the all-one received pair gives the exact nonlinear trusted budget there. This sharpens the weaker odd-width lower bound recorded in the predecessor note. For even w, the present count is exact **at R**, not asserted to be maximal over all received words or sufficient to color the global graph.
