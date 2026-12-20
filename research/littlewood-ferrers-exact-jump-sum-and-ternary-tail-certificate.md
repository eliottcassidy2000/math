# The clipped Ferrers remainder is an exact positive sum over jumps

The [exact weak kernel](https://github.com/eliottcassidy2000/math/blob/9e43eab3f952b444d04428f23f8f480862adfb11/research/euler-ferrers-quantile-exact-weak-kernel.md) integrates out the shifted phase. There is also a pointwise dual formula: integrate vertically over the gaps in the range of the Cantor quantile. It leaves a monotone finite algorithm that accounts for overlapping layers without selecting a privileged jump.

Use the scaled remainder U_n, δ=(3/8)^n, B(v)=1/a(v)=2(1+2·3^(−n)v), and put q(v)=Q(v+)/8. For a ternary jump t write q_−(t),q_+(t) for its two heights. On a compact interior phase interval and for sufficiently large n, the exact formula is
`
U_n(v) − 2B(v)q(v)^2
  = 2B(v) Σ_(t>v) { [q_+(t)−h_t]_+^2 − [q_−(t)−h_t]_+^2 },
h_t = (t−v)/(3δB(v)).
`
The phase at a jump uses its right-hand value in the baseline. Terms whose shift threshold exceeds the right height vanish. The formula contains no asymptotic expansion of an individual term.

Proof: after the exact slope substitution, the excess integrand at height u is 4B(v) times the difference between [q(v+3δB(v)u)−u]_+ and [q(v)−u]_+. The quantile is pure jump (its range is covered by 3^m level-m intervals of size O(8^(−m))). Applying the nondecreasing, Lipschitz positive-part map in height gives another pure-jump function. Its increments are thus the sums of its individual jump increments; there is no continuous term. For each t>v the t-increment enters if u≥h_t. The integral of [q_+−u]_+−[q_−−u]_+ from h_t upward is exactly half the difference of the squares shown above. All summands are nonnegative, which justifies interchange of the sum and the integral.

## Error if only the first m ternary levels of jumps are kept

Call the discarded positive error E_m(v). With constants uniform on the chosen compact interval, it obeys
`
0 ≤ E_m(v) ≤ C min((3/8)^m, (1+δ·3^m)8^(−m)),
∫ E_m(v) dv ≤ C δ(3/8)^m.
`
Indeed each jump contributes at most a constant times its height increment, and only to phases within O(δ) to its left. The discarded jump mass over the whole phase range is O((3/8)^m): each of the 3^m phase cells has only O(8^(−m)) internal variation. Any interval of length O(δ) intersects at most O(1+δ·3^m) of those cells. This proves the pointwise and integrated bounds. In particular at mesh comparable with δ the pointwise truncation is O(δ^log₃8) and its integrated error is of the same order (the extra δ is relative to the total skipped jump mass, not to the pointwise estimate).

This is an exact sum for the synthetic Ferrers transport model, not evidence for a prime-column law. Interior compact support avoids needing a separate wrap convention; the same derivation applies across a wrap if the extended quantile and its wrap jump are retained.
