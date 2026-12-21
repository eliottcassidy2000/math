# Zero-defect center cuts: exact histogram and a reserve-free repair

Conditional throughout on a degree-57 diameter-two Moore graph. Build on [Shannon's zero hidden modes on every nine-shore bank](https://github.com/eliottcassidy2000/math/blob/debd346b1c88a5db76c6e8b2b86b69cf03d00ed6/research/shannon-moore-nine-shore-no-hidden-mode-projective-plane.md) and [Neményi's 1,739-tie independent-endpoint theorem](https://github.com/eliottcassidy2000/math/blob/13b41081ac2a60a6bcb61be17ab2be3d1abc427d/research/nemenyi-moore-independent-endpoints-47-shores-1739-ties.md). Giving up the reserve on nine exterior shores makes Hall work, but a center cut can disappear. The exact obstruction is a single histogram. A root-edge exchange fixes up to nine such centers simultaneously, without a tie or depth penalty. This is not an unconditional 1,738 construction.

## Every allowed flow is given by exterior shore constants

Use the same coordinate-basis pin construction, removing the nonpins H in the pruning bank. Write b for the number of exterior shores, and suppose its supported minus-eight contrast dimension is zero. For an allowed divergence f in E_minus with f|H=0, the pin equations additionally give f=0 at every pin. Split its leaf values into their shore means and shore contrasts. Taking leaf contrasts in the ambient eigenvector equations shows that the contrast part is itself a minus-eight leaf eigenvector: the center contribution is constant on each shore. The contrasts vanish on the pruning bank and therefore vanish everywhere by the zero-defect hypothesis.

Let a_q be the common leaf value on exterior shore q and zero on the others, and T=sum a_q. The leaf equations give the value -T-7a_i at center i, and the center equations give 8T at the root. Conversely these formulas satisfy all the eigenvector equations for arbitrary rational a_q, by the perfect matching between each pair of shores. This gives the whole flow space, of dimension b, including the radial direction. In particular one may choose a_q to be distinct successive powers of 128 and read all cuts by integer arithmetic.

## Exact cut test

Take a minimum path cover of the pins and match one terminal endpoint per path to its own distinct exterior child. Attach the other endpoint to its original center. The terminal endpoints are independent, since otherwise two paths could be joined. At b=9 use all nine shores for the match: the independent-endpoint Hall estimate in Neményi's proof uses nine candidate shores, irrespective of whether a tenth shore exists.

Each pin-path or exterior singleton cut has flow a_q for its child shore q. The untouched-root edge to an exterior center q has cut flow
`g_q=(49-u_q)a_q-T`,
where u_q is the number of leaves taken from q to serve as children. This linear form is nonzero for b>=2, as a different exterior coordinate has coefficient -1. For a pruning center i the cut is exactly
`sum_q (c_iq-1) a_q`,
where c_iq counts reparented children from q below i. Thus the only bad centers are the pruning centers with one child from each exterior shore. This is a necessary and sufficient histogram test for the unexchanged tree.

## Repair up to b bad centers

Assign the bad centers injectively to exterior shores. If bad center i was assigned shore q, let y be its unique exterior child from q. Remove the original root-to-q edge and add the original Moore edge from exterior center q to y. Before the exchange the two subtrees rooted at i and q are disjoint. Hence the change attaches the whole exterior-center subtree to y and still gives a tree. Different exchanges use disjoint such pairs of subtrees, so may be done simultaneously.

The new edge q-y has cut g_q. The old center cut at i now has flow g_q rather than zero. The cuts along the previously used pin path from i to y have flow a_q+g_q=(50-u_q)a_q-T, again nonzero by a different exterior coordinate. The other cuts retain their flow forms. Thus all cuts admit a common rational divergence with no zero; the powers of 128 also work, since each nonzero form here has integral coefficients of absolute value at most 56, and the leading nonzero term dominates all others. Every exchanged edge has positive mass 63, so the common-displacement addresses still have denominator 64. The tree spans the same retained labels and keeps the full rank proof. No extra tie is introduced.

At b=9 there are 1177 pins and 1738 tree edges. It now suffices to find one endpoint matching with **at most nine rainbow center histograms**, rather than none. Neither the spectral rank check nor reserving a shore is required on that bank. This finite matching condition is not proved here; the established overall upper bound remains 1739.