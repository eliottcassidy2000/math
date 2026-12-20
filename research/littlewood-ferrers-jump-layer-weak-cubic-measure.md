# The Ferrers jump layers have a cubic Stieltjes limit

The [pointwise jump-layer calculation](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) tracks a single ternary jump of the synthetic Cantor quantile. Summing over *all* jumps has a clean weak limit.

Let δ=(3/8)^n, let s=3^(−n)v, and let U_n(v)=8^(2n)R(s) be the rescaled remainder after the two earlier terms are subtracted. For every continuously differentiable test function φ compactly supported in (1/3,1),
`
lim ∫ φ(v) [U_n(v)−Q(v)^2/16] dv / δ
   = (1/64) ∫ φ(v) d[Q(v)^3].
`
Values of Q at a jump can be taken on either side in the Lebesgue integral. The limit measure is purely atomic: at any ternary jump t, its mass is (Q(t+)^3−Q(t−)^3)/64. It has no diffuse contribution from the accumulation of smaller jumps.

**Proof.** On a fixed compact phase interval containing the support, the rescaled integration variable w in the pointwise formula remains bounded independently of n. The confinement proof in the preceding note applies uniformly on that interval. There is a fixed W large enough to truncate all relevant w integrals and all their shifted tests. Replacing a=1/(2(1+s)) by 1/2 in the positive part costs O(3^(−n)) uniformly, and this error divided by δ tends to zero as (8/9)^n. Thus write f_w(v)=[Q(v)/8−w/2]_+ and replace U_n(v) by 4∫_0^W f_w(v+3δw) dw. The constant-phase triangle is 4∫f_w(v)dw=Q(v)^2/16.

For each w, translation of v puts the difference quotient on the smooth test: [φ(v−3δw)−φ(v)]/δ tends to −3wφ'(v). The compact support and bounded w interval justify dominated convergence without requiring uniformity in Q. Now
`
12∫_0^W w f_w(v) dw
  = 12∫_0^(2q) w(q−w/2) dw
  = 8q^3 = Q(v)^3/64,   q=Q(v)/8.
`
Integration by parts is precisely the displayed Stieltjes formula. With a bounded second derivative on φ the scaled error in this test is O_φ(δ+(8/9)^n). Using the exact triangular term Q(v)^2/(32a) and expanding around the varying slope gives the same weak limit.

**Why it is all jumps.** The self-similar range of Q is covered by 3^j intervals of length O(8^(−j)) and has zero length. Its complementary gaps give the jumps; their lengths exhaust its full variation. Cubing is Lipschitz on the range and preserves its measure-zero property, so the same reasoning applies to Q^3. In particular the cubic jump weights add exactly, without an extra continuous correction. This is a synthetic transport identity, not a statistic of the actual prime walls.
