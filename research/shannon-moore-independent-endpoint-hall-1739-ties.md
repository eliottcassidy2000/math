# 1739 depth-six ties: independence-aware Hall, exact zero hidden modes

Conditional on Moore-57. The path-cover construction of Hadamard/Erdos can use 47 pruned shores (ten outside, one reserved). The seventh-moment test produces zero complementary -8 modes. Then the cost is 3249-47*56+1122=1739, nine above the target.

## Stronger expansion for independent endpoints

Let m=47, b=10, and X be any independent set of w leaf vertices in the m pruning shores. Write w_i for its counts by shore and z=A1_X for the full leaf adjacency. A² has diagonal 56, off-diagonal 0 within a shore, and off-diagonal 1 for nonadjacent vertices of different shores (all such pairs share exactly one leaf neighbor). Thus
||z||²=56w+w²-sum w_i² ≤ 56w+w²-w²/m.

On the pruning shores z is zero at X itself, by independence. Its sum there is (m-1)w, so its squared norm there is at least (m-1)²w²/(56m-w). One whole reserved shore receives w edges, with squared norm at least w²/56. On the remaining nine outside shores the sum is 9w, and the squared norm is therefore at most
w D(w), D(w)=56+(1-1/47-1/56)w-46²w/(2632-w).
The neighborhood size is at least 81w/D(w), by Cauchy-Schwarz.

In fact D(w)<81 for every 0<w<2632: multiply 81-D by 2632-w to get
65800-438w+(2529/2632)w²,
a positive quadratic (its discriminant is negative). Every subset of the selected endpoints is independent, so Hall applies, with a full reserve shore.

## Ten-shore complement has a zero-mode choice

Use the exact sixth/seventh moment bounds of [the heptagon read](./shannon-moore-seventh-moment-1754-ties.md) with b=10 and q(x)=100x³+44x²-1451x-219. The nonnegative spectral polynomial is (7-x)q(x)²; its leading degree-six coefficient is positive and degree-seven coefficient negative. The exact upper mean of the test divided by its value at -8 is
25465661219549659046400 / 27355587336075038040000 < 1.
Hence some ten-shore bank has zero -8 modes. Its complementary pin rank is exactly 1672-550=1122.

Choose any coordinate pin basis and minimum disjoint path cover of the induced pin graph. Terminals of distinct paths cannot touch; one terminal per path forms an independent set. Match terminals to exterior leaves using the proven Hall bound. Preserve the other endpoint as a child of its original center. The cut-flow proof in [Erdos's 44-branch construction](./erdos-moore-path-cover-44-branches-1745-ties.md) applies unchanged: each pin-tail cut contains one outside leaf, and the reserved shore witnesses the center cuts. Every tree edge carries nonzero rational flow; the comparisons retain depth six.

This is a 1739-tie construction conditional on the graph, not a solution to Moore-57. For nine or fewer outside shores the same quadratic does not establish the needed Hall inequalities. The separate nine-shore zero-mode theorem supplies an exact 1738 raw budget if the smaller matching problem can be overcome.
