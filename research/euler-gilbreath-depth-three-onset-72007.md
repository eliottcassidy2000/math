# Fixed internal seams lower the depth-three wheel onset to 72,007

The [90,000 sufficient onset](https://github.com/eliottcassidy2000/math/blob/51a42d7ce4de0d0800921f33539497283f7aa987/research/gauss-gilbreath-global-depth-three-onset-90000.md) for the full depth-three cap-nine wheel lowers to **72,007**. For every integer p≥72,007 coprime to 105, increasing p by 105 changes the optimal span and cell count by 105H and 18H, respectively, with H the known switching coefficient in that residue class.

A crossing record has r≤63 crossings, hence for r≥1 it has r−1 internal pieces and only two free-end pieces. Both endpoints of an internal piece are set by the adjacent crossing edges. Its displacement is p plus a signed intercept of magnitude at most 16 by the [endpoint transfer proof](https://github.com/eliottcassidy2000/math/blob/79c70dcd52a4455ce6a45e580bfb39a0008f5b59/research/lagrange-gilbreath-depth-three-global-explicit-wheel-onset.md). It cannot use a short acyclic route in the claimed range (such routes have displacement at most 630). Thus its cell intercept is at most ceil((6·16+38·70)/35)=79, by the known least-charge range. A free end still gets the original bounds 630 and 118 on span and cell intercepts. Crossings themselves give at most 9 span and 1 cell each.

Consequently the uniform total absolute intercept bounds are

    I_span  ≤ 2·630 + 62·16 + 9·63 = 2819,
    I_cells ≤ 2·118 + 62·79 + 63   = 5197.

For r=0 there is just one free piece and these bounds also hold. The slope spacings are 1 and 6/35. A lower slope therefore cannot win for p>2I_span or p>2I_cells·35/6, respectively; both thresholds are below 72,007. Above the earlier short/long cutoff T+245+ceil(67·70/6)=72,007, every feasible record is affine within its residue class, so the winning slopes are already the limiting ones. This is a sharper sufficient cutoff, not a claim about the last exception, actual prime attainment, or the prime-2 wall.
