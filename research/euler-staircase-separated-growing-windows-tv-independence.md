# Separated growing staircase windows are independent in total variation

The [strong mesoscopic sine transfer](https://github.com/eliottcassidy2000/math/blob/c1cdb70a8b81cabc0b00c335b57b3b12399ffe02/research/gilbreath-staircase-strong-mesoscopic-sine-transfer.md) applies to one bulk window. It also yields a joint product approximation for a fixed number of widely separated windows. Let the named intervals I_a be in one compact part of the bulk, of lengths l_a=o(m), with minimum pairwise site separations g_ab. Suppose g_ab / max(l_a,l_b) tends to infinity. Then the entire concatenated bit vector is within

    O( sqrt( sum_a l_a/m + sum_{a<b} sqrt(l_a l_b)/g_ab ) )

in total variation of **independent discrete sine processes**, one restricted to each named interval. This applies to every test of the bits, not just normalized counts or fixed-dimensional marginals.

## Keep the off-diagonal block separable

Use the gauge and separable amplitudes in the strong transfer proof. On an active/inactive block from two different intervals, the entries are the product of bounded diagonal factors, a phase `sin(π(i−j)/2)`, and a constant times

    [2 sqrt(xy)/(x+y)] [(1−y²)/(1−x²)]^(1/4) /(i−j),
    x=i/m, y=j/m.

The transposed orientation exchanges the smooth factors. Same-parity entries vanish between the windows. Expand the smooth two-variable multiplier around the two interval centers in a fixed complex polydisc: all centers stay in the compact bulk, so on sufficiently short intervals the absolute sum of Taylor coefficients times the radii powers is uniformly bounded. For the denominator, expand around the signed distance D between the centers,

    1/(i−j) = D^(-1) Σ_{k≥0} (−1)^k ((i−i_center)−(j−j_center))^k / D^k.

After the binomial expansion the absolute sum of the coefficient bounds is at most 2/|D| once the sum of half-widths is at most |D|/2. Each separable term has trace norm at most sqrt(l_a l_b) times its coefficient bound. The phase is a sum of two separable complex phases and does not change the order. Multiplication by the diagonal amplitudes and restricting to the parity blocks preserve this upper bound. Thus each off-diagonal block costs O(sqrt(l_a l_b)/g_ab) in trace norm. Merely bounding every entry and then using matrix rank would lose a window-size factor.

Compare the full compressed kernel to the block diagonal matrix of the sine restrictions. Its diagonal block errors are O(l_a/m) in trace norm by the linked one-window theorem; sum these and the off-diagonal costs. The same projection-lift TV inequality gives the stated estimate. The block-diagonal comparison really does give independent laws, by the determinant formula. For equal lengths l and gap g the two-window error is O(sqrt(l/m+l/g)). This describes a fair geodesic observation model, not prime adjacency.