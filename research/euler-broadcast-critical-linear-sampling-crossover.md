# Critical broadcast: the exact finite-size linear sampling curve

The [varying-level adaptive exponent](https://github.com/eliottcassidy2000/math/commit/10b38e0db79a38acc6d4facfd0d3562ba644200c) assumes a summable resistance profile. At the boundary λ²=1/d, the full binary-broadcast linear signal goes to zero, but one can ask how many reads retain a given fraction of that diminishing signal. This note works for any arity d≥2; it concerns optimal linear estimates only.

Let N=d^n and 1≤k≤N. The minimum energy R(k) of unit flow to an optimally selected set of k leaves satisfies, uniformly in n,k,

    R(k) = (1−1/d) log_d k + N/k + O_d(1).

To see this put m=floor(log_d k). By Cauchy–Schwarz each depth j has squared load at least 1/min(d^j,k). The edge resistance is (1−1/d)d^j, so the resulting lower bound is exactly

    (1−1/d)m + (N−d^m)/k.

For an upper bound use equal leaf weights on a consecutive digit-reversal window. At depths j>m the selected leaves are in distinct cylinders, so the lower bound there is attained. At j≤m, the d^j integer occupancies are balanced to terms differing by at most one. If their mean has fractional part h, the sum of squared normalized loads is 1/d^j+d^j h(1−h)/k². The total extra energy is therefore at most

    (1−1/d)/(4k²) Σ_{j≤m} d^(2j) ≤ d/[4(d+1)].

This is an additive constant, regardless of the extent to which optimizing the weights can improve it. The displayed crossover formula follows.

The best squared linear correlation is 1/(1+R(k)); full readout has R(N)=(1−1/d)n exactly. If kn/N→c∈(0,∞), the squared correlation retained relative to full readout tends to

    c(1−1/d) / [1+c(1−1/d)].

If kn/N→0 the fraction is zero; if kn/N→∞ it is one. In particular at criticality N/n is where the sampling penalty becomes comparable to the unavoidable height penalty, not where constant absolute advantage becomes possible. Example at d=2: using about 2N/n reads retains half the full squared linear correlation. This does not bound Bayes or adaptive performance relative to full reads.
