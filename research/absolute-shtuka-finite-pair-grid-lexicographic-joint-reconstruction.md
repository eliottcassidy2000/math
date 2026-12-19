# From the signed edge law to the full finite filtration pair

The [source pair measure and shared-grid energy](./absolute-shtuka-pair-filtration-shared-grid-exact-difference-reconstruction.md) and [optimal finite edge bank](./absolute-shtuka-pair-grid-one-shift-optimal-finite-bank.md) recover an oriented difference. A single marked positive scaling lets the same instrument read the **whole** joint table of two finite filtrations, with no triple coupling. With both marginal laws given, exactly `mn` energy reads suffice for an `(m+1) by (n+1)` table; this budget is tight for unrestricted real masses. This is not an all-prime or three-flag gluing theorem.

## Source operations

At the checked source ref, [M59505](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L24-L43) defines translations, positive rescalings and displaced grid rounding at the step level. Let the two ordered threshold alphabets be a_0<...<a_m and b_0<...<b_n. In [M49636](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49636.lean#L14-L19), monotone affine changes of either threshold argument turn joint tails into the pushforward of the same pair measure. The construction below uses exactly that compatibility; it does not change the physical flags or their finite relative position.

Choose L>0 with L times the minimum b-gap greater than a_m−a_0 (if n=0 no separation condition is needed). Encode cell (i,j) by
```
d_ij = (a_i−a_0) + L(b_n−b_j).
```
This is one difference after a positive rescaling and translations. It is nonnegative with all codes distinct. Increasing d orders rows by decreasing j and, within each row, by increasing i. On levels a_i=i, b_j=j, the smallest-span integer mixed-radix realization is L=m+1; then the codes are precisely 0,...,(m+1)(n+1)−1. No distinct integer codes can have smaller span by counting.

## Exact bank and inverse

For grid width δ let R(δ) denote the phase-averaged squared rounded difference divided by δ. From the two possible rounded differences at a point,
```
R(δ) = E[D] + 2 Σ[k≥1] E[(D−kδ)_+].
```
Indeed for d with k=floor(d/δ), the pointwise right-hand side is (2k+1)d−δ k(k+1). The baseline E[D] is already known from the marginals. For every cell with j<n and i>0, choose δ_ij strictly between d_ij and its immediate predecessor in the ordered codebook. This is a fixed bank of mn widths.

Process rows j=0,...,n−1. Within a row process i=m,...,1. At δ_ij, all codes smaller than d_ij have zero excess above the baseline; all codes larger than d_ij have already been solved. The coefficient of its own unknown mass is positive, at least 2(d_ij−δ_ij). Subtract the larger codes' contributions and divide. Fill i=0 in that row by its named row total. Then fill the final row by its named column totals. This gives every cell and hence the source pair's quadrant tails. On the integer chart, δ_ij=d_ij−1/2 gives coefficient exactly one: the code d_ij is at least 2, so only the first hinge is active.

For example at levels 0,1,2 against 0,1,2, L=3 gives codes, in decoding row order, (6,7,8), (3,4,5), (0,1,2). The four measured widths are 15/2, 13/2, 9/2, 7/2, in that order; codes 6 and 3 are filled in from their named row totals.

## Sharpness and scope

At fixed strictly positive marginals, differences of tables form the row- and column-zero matrix space of dimension mn. Any run using fewer than mn widths gives fewer than mn linear forms. Start at a strictly positive table and perturb by a sufficiently small nonzero vector in the common kernel of those forms. This leaves the transcript unchanged even for adaptive widths, since each later width sees the same answers. Thus no such read bank works for every real probability table. For rational tables the same reasoning gives sharpness when all chosen widths and thresholds are rational, using a rational kernel perturbation. We make no corresponding dimension lower bound for discrete tables with fixed known denominator or arbitrary irrational analog reads.

Every rational nonnegative table can be realized by simultaneously split filtrations of a finite-dimensional rational space after a common normalization: choose an integer number of basis vectors for each cell. Thus the rational inverse and restricted lower bound are not based on impossible pair tensors. This does not give a common chart on three filtrations. Retaining this entire pair measure is still less than retaining a compatible higher-order object, as illustrated in the [source-linked triple obstruction](./absolute-shtuka-three-filtration-joint-law-gram-passes.md).
