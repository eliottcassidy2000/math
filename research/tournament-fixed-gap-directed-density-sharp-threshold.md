# Directional cut expansion needs two particles and two vacancies

The [directed cut-curvature obstruction](https://github.com/eliottcassidy2000/math/blob/3879fe6033abaedd4e274d58cbedb48a24c25852/research/tournament-fixed-gap-directed-cut-curvature-obstruction.md) optimizes uniform directional rates r,l>0 at interior densities. In fact its optimized instantaneous logarithmic rate

    −(r+l)+2 max(r,l) cos(π/m)

holds for **every 2≤k≤m−2**, not only 3≤k≤m−3. When r≥l the two neighboring contributions in the adjacent-start derivative are simultaneously maximal at neighbor occupations a=1,b=0. This assignment needs one extra particle and one extra vacancy outside the adjacent pair, so it is available throughout that range. At either boundary bond only one neighbor is prescribed and the same density range is sufficient. Reverse the occupations when l≥r. The previous Perron argument therefore gives the same optimum and the same sine price. In particular at rates (2,1), the first expanding path in this range is m=5, and either k=2 or k=3 already exhibits unavoidable expansion.

In contrast at k=1 every ordered adjacent start has a=b=0. The price matrix acts by

    (Tw)_j = l w_(j−1) − (r+l)w_j + r w_(j+1),

with zero exterior prices. The positive eigenvector is w_j=(sqrt(l/r))^j sin(πj/m), and its rate is

    −(r+l)+2 sqrt(rl) cos(π/m) < 0.

Every adjacent pair realizes this same logarithmic derivative. Better still, the weighted prefix statistic has a closed linear drift after centering at stationarity: its difference for two ordered starts evolves exactly at this rate, because the particle's position follows the birth–death heat equation. The monotone coupling and Lipschitz statistic therefore give exact all-time contraction between any starts (single-particle positions are totally ordered). Exchanging particles and holes gives the same rate for k=m−1 with r,l reversed. Thus the extra particle and extra vacancy, not the size of the abstract Ferrers graph alone, are what let both neighboring cuts amplify simultaneously.

These are local atomic-hop conclusions, not effects on the mixed-clock Steiner placement.
