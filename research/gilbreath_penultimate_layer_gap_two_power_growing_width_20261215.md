# Gap two stays optimal for a power-growing number of starts at the penultimate address layer

**Theorem.** Let N=2^k and α=log₂3. Put θ=(α−1)/α=log₃(3/2)≈0.36907. For an absolute c>0 and all sufficiently large N, if 2≤t≤c N^θ, then the unique t-start minimizer of the shared Gilbreath correction **address count mod 2^k** is {0,2,…,2(t−1)}, up to translation. This is an address-layer statement, not the summed correction-bit budget or a prime sign estimate.

The [fixed-width proof](https://github.com/eliottcassidy2000/math/blob/7a14f3a439c39974e1584b761cefa7a509f5e4cb/research/gilbreath_penultimate_layer_every_fixed_width_eventual_gap_two_20261215.md) gives the exact shape extremal coefficient f_t and its rigidity. The new step is to keep the full-span penalty in the comparison: this pays the fringe error for large spans instead of asking the hole-density gap alone to pay it.

## Uniform constants on the leading shapes

Let b=ceil(log₂ t). The dyadic coefficient recurrence gives
```
f_t = (2^(b+1)+1−t)/(2·3^b),
f_j−f_(j+1) = 1/(2·3^ceil(log₂ j)).
```
Indeed consecutive differences are divided by 3 on splitting an index by two, and f_1−f_2=1/2. Consequently f_t≥(1/3)t^(1−α). For any shape S of size t other than a translate and dyadic dilation of a consecutive strip, F(S)≤f_t−δ_t with δ_t≥1/(18 t^α): one of the two union sizes after the mixed-parity split has risen by at least one. The formula for common interior holes is I=3^(k−2)F(S)−C_1/2 when the half-span fits under N/4. For the consecutive reduced shape S₀={0,…,t−1}, one has C_1≤3^b≤3 t^α, since its low-bit intersection is always a submask of its first low coordinate.

## Compare candidate and competitor

Write F₀=N(N+1)/2. The address cost of the gap-two candidate is at most
```
F₀+2N(t−1)−f_t N^α/9+(3/2)t^α .
```
Choose c so that c^α≤1/108. Then f_t N^α/9≥4Nt, while t^α=o(Nt) uniformly in the stated range. The candidate beats F₀. Thus every optimal bank has one parity, because even one mixed-parity pair costs more than F₀.

Write competing starts as 2S, normalized with half-span s=max S. The total dropped holes are at most t·3^(k−2), obtained by counting single-start holes separately. If any gap is ≥N/2 the full union pays ≥N²/4 above F₀, which cannot be recovered since t N^α=o(N²) (θ+α<2). Otherwise the high N/2 rows alone charge N s above F₀; optimality forces s≤t N^(α−1)/9=o(N). The last relation uses θ+α−1<1.

For this whole competitive range, the full-address increment is at least 2Ns−2s²: sum Ng−g(g−1)/2 over the gaps g. The common interior holes cost at most F(S)N^α/9; at most 3s² further holes occur on the fringes, as shown in the fixed-width proof. Therefore subtracting the candidate upper bound from the competitor lower bound gives
```
2N(s−t+1) − 5s² + (f_t−F(S)) N^α/9 − (3/2)t^α .
```
If s≥2(t−1), the first term is at least Ns, which dominates the quadratic and t^α terms uniformly. Otherwise s<2(t−1). In that range the only dyadic dilation of a consecutive shape is S₀ itself. Every other shape pays the coefficient gap δ_t, so the difference is at least N^α/(162 t^α)−20 t²−(3/2)t^α, eventually positive uniformly since θ(α+2)<α. This proves the theorem.

The exponent comes from making the candidate beat the single-start baseline, which excludes mixed parity. The proof does not establish a transition at that exponent or say which larger widths still favor the even strip. Compare the [wide-strip cumulative-bit theorem](https://github.com/eliottcassidy2000/math/blob/a7992b113c3f315cc47b63b06acfe452fdfd92b3/research/gilbreath_wide_strip_all_precision_isoperimetry_20261215.md): it minimizes a different quantity. The two optima need not agree, and neither result addresses the Gilbreath wall.
