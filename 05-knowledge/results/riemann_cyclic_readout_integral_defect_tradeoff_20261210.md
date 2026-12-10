# Fastest cyclic readout: the full depth staircase and its integral cost

In the [cyclic readout problem](https://github.com/eliottcassidy2000/math/commit/dd586a93ef680ca269d92c81caee757162a7b844), take A=⊕_(i=0)^(n−1) O_E J^i over an unramified cyclic extension E/F of degree n, with J^n=p and v_F(p)=e. A stable vertex has nonnegative cyclic gap vector d of sum e; its Frobenius orbit size is the least cyclic period of d. Fix an admissible orbit size q, so q|n and n/q|e, and write m=eq/n.

The optimal orbit does not just minimize the last readout depth. It simultaneously minimizes the depth of **every original coefficient band**, with depth 1+m floor(i/q) at band i. Its stabilizer intersection descends to the order

    B_q = ⊕_(i=0)^(n−1) π^(−m floor(i/q)) O_E J^i.

This order and the [canonical normalized chart](https://github.com/eliottcassidy2000/math/commit/3961b9860fd0e7aeb67d0f6b5a76beba4f4e4573) measure different costs:

| Invariant of the fastest q-chart orbit | Exact value |
|---|---:|
| Enlargement length of B_q over A | n e(n−q)/2 |
| Length of trace-dual defect B_q^#/B_q | n e(q−1) |
| Additive commutator quotient | O_F ⊕ (O_F/π^m)^(q−1) |
| Coefficient depth of the conductor into A, in band i | m floor((n−1−i)/q) |

In particular the most economical reading can cost integral information even at the smallest admissible chart count.

## Staircase and defect

An i-window in a periodic q-block contains floor(i/q) copies of the block mass plus a nonnegative remainder. Concentrating the entire block mass at one position gives, for each i, a window whose remainder avoids that position. The minimum sliding sum is therefore m floor(i/q), the smallest simultaneously possible over all i. Its last band is the previously found scalar optimum, and an optimal last band already forces concentration in one gap. Reading a band adds one to its minimal sliding sum. Preserving all charts, after descending the rotated entries, allows a negative coefficient exactly down to minus that sliding sum; this gives B_q.

Put b_i=m floor(i/q). The total enlargement is n Σb_i, which equals n e(n−q)/2 by summing the repeated blocks. For i>0, the trace dual has coefficient depth −e+b_(n−i), by the unramified perfect trace pairing. Thus the excess above B_q is e−b_i−b_(n−i), equal to zero if q|i and m otherwise; band zero has no defect. Summing with local rank n gives n e(q−1).

All nonzero bands are additive commutators, by commuting with an unramified element whose residue-field conjugates are distinct. The opposite-band brackets at grade zero give the submodule (1−σ^q)O_E+π^m(1−σ)O_E, using the same zero-or-m excess. This includes the case q=n where the first term is zero and the case q=1 where the second term is redundant. In an integral normal basis, the first relation identifies each of the q cycles, and the second kills π^m times their successive differences, leaving the stated free class and q−1 identical torsion classes. The conductor, as an ideal contained in A, has band-i depth max_j(b_j−e floor((i+j)/n)); the nonwrapping maximum occurs at j=n−1−i, and wrapping terms are nonpositive.

## If preservation of the full normalization is required

There is no alternative q-chart orbit preserving the full canonical normalized order. In fact its stable diagonal vertices are **exactly** the rounded canonical vertices. To see this, the normalized order contains π^(−floor(ie/n))J^i. Therefore every cyclic window of length i in the gap vector must have sum at least floor(ie/n), and the complementary window gives the upper bound ceil(ie/n). With x₀=0 for lattice coordinates x_r, put y_r=−x_r−re/n. Differences y_s−y_r, on going cyclically from r to s, are these window sums minus their means. They all have absolute value strictly less than one. The range of y_r is therefore shorter than one. Setting t=max_r(−y_r), with y₀=0, gives 0≤t<1 and

    x_r = floor(t−re/n)

for every r. These are precisely the rounded vertices, which form one orbit of length n/gcd(n,e). Thus changing the readout depth away from the canonical alternative genuinely changes the preserved order; it is not an artifact of the choice of frame. This proof concerns only local cyclic orders.
