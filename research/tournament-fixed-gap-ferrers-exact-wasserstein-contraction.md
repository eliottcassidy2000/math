# The sine-weighted Ferrers metric contracts at the exact heat rate

The [reflecting-path heat law](https://github.com/eliottcassidy2000/math/blob/91ef7ffbdf3cf2ea1f0834cb64b3102ff8137dc4/research/tournament-31-atomic-ferrers-hop-exact-spectral-gap.md) and the [static prefix transport formula](https://github.com/eliottcassidy2000/math/blob/3f5c3f6332ba5658eb7572252d64f946ff5d3d9d/research/tournament-fixed-gap-atomic-schedule-Gaussian-distance.md) combine into an exact two-start transport statement. On one compressed path of m positions with a fixed particle count, let

    d(A,B)=Σ_(j=1)^(m−1) sin(πj/m)|H_j(A)−H_j(B)|.

Give each legal hop rate one, and let P_t be its transition law. For all A,B the minimum expected d-cost of coupling P_t(A),P_t(B) is at most e^(−λt)d(A,B), where λ=2−2cos(π/m). If the two prefix profiles are ordered, equality holds **at every t**. The distance here is a weighted atomic transport; it is not the batch replacement count or the unweighted hop metric.

For ordered starts use the order-preserving graphical coupling of the heat proof. Under that coupling, the distance is the difference of the sine-weighted prefix statistics, without absolute signs. Its expectation is exactly e^(−λt) times the initial difference. Conversely the sine-weighted prefix statistic is 1-Lipschitz for d, so in any coupling its expected difference is a lower bound on the expected distance. This proves equality directly, without invoking a duality theorem.

For unordered starts, take C to be the pointwise minimum of the two prefix profiles. This is a valid prefix profile: both functions are nondecreasing with successive increments at most one, so their pointwise minimum has the same properties and the required endpoints. Since d(A,C)+d(C,B)=d(A,B), apply the ordered equality twice and glue the two couplings over their common law at C. The triangle inequality gives the bound. Equivalently the weighted edge lengths on the Ferrers graph are sin(πj/m) for a hop across cut j, and d is their shortest-path sum. The weighted contraction therefore holds uniformly, and its coefficient cannot be improved at any positive time.

For a fixed component with several gaps, sum these metrics and run the gaps independently. The exact uniform contraction coefficient is e^(−t min λ_i) over active gaps. A pair that differs by an ordered change in just one slowest gap witnesses equality. Physically frozen gaps are omitted. The result uses recorded cut addresses; a different choice of cost (notably a jump or unweighted replacement) need not have this exact coefficient.
