# The crossing-layer cut LP has a sharp logarithmic gap at arbitrary cut distance

2026-12-11. Matches the order of [Gauss's logarithmic rounding theorem](gauss_crossing_clock_layers_log_approx_arbitrary_distance_20261211.md). The gap persists for an arbitrarily large *common* target D, with simple reports and only one residual unit of demand on each obstructing cut. This does not conflict with the near-one guarantee for a diffuse LP solution.

## Exact covering reduction including the relaxation

Start with sets A_1,…,A_n covering a universe of L elements. Use one reporting root r, a free core of D+1 clocks C, and a clock v_i per set. For each element e its required layer is

    C ∪ {r} ∪ {v_i : e∈A_i}.

Within the core all clique edges have cost zero. Attach each v_i by zero-cost reports to D fixed distinct core clocks. The root has D−1 zero-cost reports to distinct core clocks, plus the optional cost-c_i report r v_i for each set. No other pairs are needed (forbid them). Costs c_i are the original nonnegative set costs. Every layer has target D.

Setting all free edges to one cannot hurt. A cut splitting the core already has at least D clique edges. A cut not splitting it, but separating any set clock from it, receives its D free attachments. Only the cut isolating r can be critical: its free contribution is D−1, so it requires

    Σ_(i:e∈A_i) x_(r v_i) ≥ 1.

Consequently the integral report problem is *exactly* the original weighted set cover, and the min-cut LP is *exactly* its ordinary fractional relaxation with x∈[0,1]. The root-cut inequality also remains a necessary condition for any fractional solution that has not filled all free edges. The reduction works for D=1, and making D arbitrarily large does not change the essential residual unit. Distinct prime labels for the L sets make them realizable as actual prime layers of least periods if needed; higher layers are absent because the periods are squarefree.

## Explicit logarithmic family

Have 2m set clocks, and use one element for each m-subset U⊂[2m]; let its containing sets be precisely the clocks of U. Then each root edge costs one. The all-(1/m) fractional vector costs 2 and is optimal by averaging the root-cut inequalities over all U. An integral bank must select at least m+1 root edges, since its complement otherwise contains an m-set, and m+1 suffice. Thus the gap is exactly (m+1)/2 while L=binom(2m,m), giving Ω(log L). In particular any claim of a uniform constant-factor rounding of *this LP* is impossible even with a common prescribed distance tending to infinity. The construction uses high-cost-free saturation in the root cuts: D−1 exact reports remain there before the one disputed report. This pinpoints why a large-distance hypothesis without a diffuse residual hypothesis cannot give a uniform near-one factor.

One may replace zero costs by arbitrarily small positive rational costs: if their total is o(1), the same root-cut lower bounds and the same filled-core upper construction preserve the asymptotic gap. The result is a limitation of rounding this relaxation, not an impossibility for every combinatorial optimization algorithm or for a genuinely laminar family.
