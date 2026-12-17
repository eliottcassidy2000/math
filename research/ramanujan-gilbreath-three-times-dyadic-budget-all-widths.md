# The entire three-times-dyadic Pascal budget curve

Let (d=2^j) and fix the constant coefficient to 1. On the first (n) binary masks, apply subset zeta (evaluate a multilinear polynomial on their indicator vectors). With at most (3d) nonzero coefficients the minimum **unpunctured** output support, over any field, is 1 for (n<2d). For (n=H+U), where (H) is a power of two, (H\ge 2d), and (0\le U\le H), it is
[
\boxed{\max\{H/(2d),\lceil U/d\rceil\}.}
]
The formulas agree at overlapping endpoints. This extends the [seven-point family](https://github.com/eliottcassidy2000/math/blob/895e3f779841343af25488de688b0d735b5ae9d6/research/gilbreath-seven-times-dyadic-exact-three-times-budget.md) and the [first-plateau result](https://github.com/eliottcassidy2000/math/blob/5f8956842d0b20be8375bf9ae8344cb71c0dbc5a/research/gilbreath-truncated-pascal-every-budget-plateau-and-dyadic-frontier.md) to every intermediate width at this budget. E.g. at (H=64,d=4) there are eight outputs through width 96, then one additional output per four sites (rounded up), reaching 16 at width 128.

## Proof

Put (S=H/(2d)). Split coefficients into the low sheet (a) with (H) sites and the high sheet (b) with (U) sites. The output sheets are (Z_H a) and (Z_U(a|_U+b)), since the prefix is closed under submasks. Use the full-cube marked staircase (a marked input with fewer than (2^{k+1}) coefficients has at least (H/2^k) outputs), and the marked product inequality (input support times output support at least the width), as in the linked work. The lower sheet therefore has at least (S) outputs. This settles (U=0).

If the upper constant cancels and the lower sheet has fewer than (2d) coefficients, its output count is at least (2S), sufficient. Otherwise (b) has at most (d) coefficients, with constant (-1). Its output has at least (\lceil U/d\rceil) nonzeros by the product bound. It is the difference between the two output sheets on their common (U) indices, so their combined support has at least that size.

If the upper constant does not cancel, the upper sheet after merging is itself a marked input of budget at most (3d) (scale its constant to 1). Induct on width. For (U\le H/2) the existing (S) lower outputs suffice. For (H/2<U\le H) and (H/2\ge2d), apply the induction formula at lower cube (H/2) to the upper prefix on its own: its support is at least (\lceil (U-H/2)/d\rceil=\lceil U/d\rceil-S). If instead (H=2d), (S=1), and an upper constant suffices for that same inequality. The endpoint (U=H) poses no recursion issue: (U<n). If (n<2d), restrict the full point indicator at zero on the next cube to this prefix; its support of coefficients is (n\le3d) and it has one output.

## One witness for the full ramp

Take (P=\prod_{i<j}(1-x_i)) on the low (j) bits. Let (x_k) carry binary weight (H/2) and (x_{k+1}) weight (H). Use (P(1-x_k-x_{k+1})) on the prefix (discard coefficients outside the prefix). This takes at most (3d) coefficients. The bottom sheet contributes the multiples of (d) below (H/2), i.e. (S) outputs. The top sheet contributes, in its own coordinates, exactly the multiples of (d) from (H/2) through (U-1). The three-term high-bit factor is the nonproduct seed; the low bits only space out its nonzero values. This yields the stated integer stair-step, over every field.

An independent exhaustive binary coefficient check agrees at all widths 1 through 20 for (d=1,2,4). The induction is not about actual consecutive prime gaps. It applies only to the marked local contact-code model; no prime-wall consequence is asserted.
