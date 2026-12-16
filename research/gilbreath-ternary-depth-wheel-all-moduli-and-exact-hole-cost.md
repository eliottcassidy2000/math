# Exact hole cost for a higher-precision ternary wheel

Use the [derivative wheel for parity-optimal units](https://github.com/eliottcassidy2000/math/blob/8bb3129e2522a85919be7091fc2be1784a9b9267/research/gilbreath-odd-grade-aperture-growing-ternary-wheel.md). Fix a quotient wheel q=3^a allowed by that theorem, so every fine signed count is divisible by three. Retain the signs of the full interval's fine totals rather than just their support size.

At the proved mod-three precision, the count budget for each coarse sheet can be sharpened exactly. Write L_i for its number of slots; write D_i=dist(L_i,2qZ), and d_i for its required net selected sign (a multiple of three). Every fine class has original signed sum +1, −1, or 0. A fine class with +1 total can reduce to 0 by removing one plus or jump to +3 by removing two minuses. Similarly for −1; a class with zero needs three holes to change by three. Thus the blanket bound by max(D_i,|d_i−T_i|) can be improved by keeping the directions of all nonzero fine totals.

Let s_i be the number of fine classes of sign +1 and t_i of sign −1, so D_i=s_i+t_i. Define P_i as the sum of floor(A_c/3) across the fine classes, and Q_i analogously from minus capacities B_c. For a positive d_i=3h, the minimum hole cost with only the fine divisibility and prescribed coarse count is
```
D_i + h + 2 max(0,h−R_i),   0≤h≤P_i,
R_i = number of +1 fine classes with A_c≥3.
```
For negative d_i exchange the two signs; at zero the cost is D_i. The remaining quota balance by parity may impose extra holes, so this is a rigorous necessary test for the full stencil.

Proof: retaining net zero in every class costs D_i. Choosing +3 in a +1 class changes the cost from 1 to 2, a price of 1; only classes of capacity at least 3 can do that. All later +3 increments and all increments starting in a zero or −1 class cost 3. For h nonnegative a minimizing assignment never uses a negative class net: one can move both a positive and a negative net toward zero and reduce their costs, maintaining the same total. Therefore the h cheapest units give exactly the displayed formula. Any additional holes within a class can only remove a plus and minus pair and do not affect the signed total.

For an ordinary interval and an odd q, all nonzero fine totals in a coarse sheet need not have the same sign; explicitly they alternate with the quotient address before wrapping. Therefore the new cost can distinguish phase assignments having the same D_i but different s_i,t_i. It also charges the nonzero coarse phase sheets, not only the untouched sheet.

This is a frozen arithmetic screen, not a full Newton or prime realization theorem.
