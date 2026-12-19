# Exact anchor-price frontier for the valid 8,192-gap Gilbreath certificate

The optimal cost with positive price a for a new prime anchor and g for an individual half-gap is the minimum of aA+gG over exactly these lower-hull vertices:

    (A,G)=(0,222),(1,182),(5,168),(11,150),(17,135),
          (25,119),(41,95),(112,24),(160,0).

The break-even ratios a/g, from expensive to cheap anchors, are 40, 7/2, 3, 5/2, 2, 3/2, 1, and 1/2. As examples, slightly above unit price the optimum is 41 anchors plus 95 gaps; slightly below it the optimum is 112 anchors plus 24 gaps. Anchors alone are optimal below half price, and gaps alone are optimal above forty times the gap price. This gives the supported weighted frontier, not the full set of feasible integer pairs.

This uses only the uncontracted allowances and measured mod-8 colors of the [26-state reader](https://github.com/eliottcassidy2000/math/blob/dc9ed2a3bddb64aa92bb3eebb550c936546cd869/research/gauss-gilbreath-linear-mixed-reader-optimal-anchor-spectrum.md). Keep its states and existing tie bitsets. Change each gap charge and refund by a factor g, each close charge from 1 to a, and the unanchored suffix from P[M]−P[i] to g times that amount. Then a bit in the optimum spectrum at A gives G=(best−aA)/g. Run this at (g,a)=(1,10000) and (10000,1) for the two extreme vertices, guaranteed by the per-bank bound of 8192 reads per type. Recursively for each proposed hull chord joining (A_l,G_l) and (A_r,G_r), take g=A_r−A_l, a=G_l−G_r. If the resulting cost equals the chord's cost, it exposes the whole face. If strictly smaller, insert the extreme tied solutions and recurse on each side. The recursion is exact: the new price tests directly whether any feasible vertex lies below that chord, and the minimum changes the direction on both sides when it does. The weighted replay needs 15 such price tests.

This concerns the finite allowance certificate with measured interior colors. It neither uses the withdrawn 57-read contraction nor proves the infinite conjecture.