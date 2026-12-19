# Moving the singleton: any bounded denominator costs cube-root displacement

Extend [Shannon's exact unit-shift obstruction](shannon-pollock-shifted-cubes-no-fixed-fcc-ratio.md) to arbitrary integer displacement d. Let five shifted indices sum to 5m, with singleton m+d and a=4m−d. In the FCC chart use twice the usual coordinates U,V,W, so the quartet has indices (a+U+V+W)/4, (a+U−V−W)/4, (a−U+V−W)/4, (a−U−V+W)/4. Positivity gives a>0. If their five tetrahedral values sum to m³, the exact cubic equation is

    4a³+12a(U²+V²+W²)+24UVW+(a+5d)³−80(a+d)=6(a+d)³.

Indeed the tetrahedral polynomial is (n³−n)/6 and the total index sum is 5m. The congruence is therefore

    24UVW = d(80−119d²) mod a.

For d≠0 the right-hand side as an integer is nonzero. If q is the reduced denominator of ANY one of U/a,V/a,W/a, then a divides q times the corresponding coordinate, hence it divides q d(80−119d²). In particular

    a ≤ q |d|(119d²−80) < 119q |d|³.

This applies even when the other two deviations are entirely free. Any fixed maximum denominator Q forces |d|≥(4m/(119Q+1))^(1/3), since 4m=a+d≤119Q|d|³+|d|≤(119Q+1)|d|³. More sharply, on any sublinear displacement sequence |d|=o(m) the bound is |d|≥(4/(119Q)−o(1))^(1/3)m^(1/3). Equivalently a sub-cube-root singleton shift forces *all three* axis denominators to grow unboundedly. At d=0 the congruence has zero right-hand side and gives no such bound, consistent with the existing pinned Pell families.

This is a displacement lower bound for transplanting the fixed-ratio construction, not a height estimate, an example attaining cube-root scale, or a bound on all Pollock representations.
