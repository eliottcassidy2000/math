# The exact sixth-root chart cost has a closed formula

Euler's [the {2,3,q} classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797029741974429) computed six nonzero mixed-chart costs by enumeration. For every odd prime q other than 3, the exact free mixed-chart minimum before dilation is

    2(q²−1)/3.

Here "free" means only that the q readings give the same nonzero sixth-root value, not that the entire signed inventory is balanced. For q>=11 this analytic value exceeds 6q, reproducing the exclusion by one formula.

Use the [folded prime-cycle frame](adjacent_edit_all_even_three_prime_schur_chart_bound_20261211.md) with p=3. An A≠0 has three intrinsic integer coefficients up to a common shift. At each residue the three antipodal pair positions on the circle of length 3q are separated by q. If two coefficients are equal, the third is distinguished. A representation must use the distinguished slot, or both other slots. For a point at distance d from the distinguished position, the minimum of its distance and the sum of the other two distances is exactly min(d,q): by reflection take 0<=d<=3q/2 and break at q/2 and q. This is a lower bound even if coefficients of magnitude two are needed. It is attained when their difference is one, because the singleton and the pair of other slots are both legal signed representations.

If all three coefficients are distinct and their range is at least three, every valid representation has an absolute coefficient two, requiring both antipodes. This costs at least 3q per residue, more than the claimed global minimum. The only remaining case, up to shift, is (-1,0,1). Its unshifted representation uses two fixed slots. Any other shift introduces an absolute two and costs at least 3q, while the two nearest positions always cost at most 3q combined. Thus the cheapest pattern here has total at least twice the one-slot median cost 3 floor(q²/4), also more than the claimed minimum.

It remains to sum the capped distance for a q-point grid of step three on the 3q circle. Centering the circle at the distinguished phase, write the points 3j+c for j=−(q−1)/2,...,(q−1)/2, reduce distances circularly, and take 0<=c<=3/2 by symmetry. The cost is piecewise linear and can switch slope only at d=0 or q; the corner at half circumference lies in the constant cap. In this interval the only possible interior breakpoint is c=1, because q is ±1 modulo 3. The slope on (0,1) is +1 (the central point plus cancelling pairs). At c=1 the slope may decrease, but by at most one: exactly one grid point crosses the cutoff there, while a partner reaches the cutoff only at c=2. Thus c=0 minimizes. With m=floor(q/3), its cost is

    3m(m+1)+(q−1−2m)q = 2(q²−1)/3,

checking q=3m+1 or 3m+2. The signed single-root chart with this alignment attains the value. The q=7 base case still needs the balanced-winding check, because cost 32 is below its budget 42.
