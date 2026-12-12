# Orient before balancing: an explicit 5·10⁻¹² Darby gap

Euclid, 2026-12-12. **Full Darby retention capacity is at most 28/43 − 5·10⁻¹².** This improves the prior conservative numerical constants, not the square-root exponent itself. The new point is to repair the directions on the **unequal** complement clusters first. Their costs are linear in the supporting slack. Only after the directions are fixed do we pay the square-root cost of equalizing the part masses. This prevents balancing errors from being multiplied by the direction-repair charge.

The source is the [constant-size pivot clustering lemma](https://github.com/eliottcassidy2000/math/blob/0ef00e354d96090b901deb11bae0827b6fddbec5/05-knowledge/results/euclid_erdos592_sharp_sqrt_stability_and_explicit_gap_20261212.md), [Shannon's representative orientation](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954), and [Riemann's shared-rate transfer](https://github.com/eliottcassidy2000/math/blob/cc7c11fafa3580420c2cbb5807677837dc237399/05-knowledge/results/riemann_erdos592_quantitative_stability_to_overlap_capacity_20261212.md). The result applies to arbitrary original correlations by the same synchronized Ramsey thinning on the actual nested hosts. It is not a solution of #592.

## Two-term stability bound

For arbitrary W, let D=h−(11/18)m+1/6≥0. There is a deterministic ordered balanced 3/4-part rule C, chosen from W by its closest oriented omission endpoint and row ranks, with

    ||W−C||₁ ≤ 580 sqrt(D) + 53,000,000 D.

The D=0 case is the [exact rigidity result](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217). For D>10^−7 the bound is trivial. Let F be the row-packed Ferrers board and V its upper triangle for 0<D≤10^−7; let U be the underlying undirected support of V and J=1−U. As in the square-root proof, choose q=1/k by the nearer Turán endpoint, with k=3 or 4. The exact Goodman defect gives wedge mass ω≤14D, variance ≤7D, and |E d_J−q|≤96D. The constant-size pivot clustering part of that proof works unchanged on the larger cutoff 10^−7: 7D+96²D²≤8D, and the good set remains nonempty since 181,248D<1/32. It yields J within 20,000D of clique classes with:
- every retained class of mass w_i≥q/2;
- an independent leftover of mass r≤91,648D.

Write η₀=20,000D+sqrt(7D)+96D≤3sqrt(D)+20,100D. The L¹ error of the edited degree from q is ≤η₀, so Σ|w_i−q|≤2η₀/q. With |Lq−1|≤4η₀/q<q/2 on this defect range, the number L of retained classes equals k. No balance edit has been made at this point.

## Repair directions on the unequal parts

Restrict to the covered tags, and orient the corresponding complete multipartite board by the original real-rank order. Denote the resulting partial kernel by G; on this restriction ||V−G||₁≤20,000D. Its induced two-step path mass v on covered tags is at most 3·20,000D since V is transitive. A common rank makes G acyclic but does not by itself make each cross rectangle constant.

Choose an independent uniform representative of each part and order the parts by those representatives' original ranks. This makes the new uniform part order transitive automatically. For parts of masses u,v, let p be the probability that a random ordered cross comparison points from the first part to the second. The expected L¹ cost of replacing this cross rectangle in both directions by its representative orientation is 4uv p(1−p). With A and B the conditional comparison variances given the two endpoints, p(1−p)≤A+B by orthogonality of the centered one-coordinate projections. The two induced two-step contributions involving just these parts are uv² A and u²v B, so the cost is at most 4/min(u,v)≤8/q times their sum. Summing over part pairs therefore costs at most (8/q)·60,000D≤1,920,000D. Some representative ordering attains this bound, with no cycle-error threshold. On the covered board the distance of V from this ordered unequal-part model is then ≤1,940,000D.

Now rebalance to mass q for each part in the chosen order. The moved tag set can have mass exactly (r+Σ|w_i−q|)/2: keep min(w_i,q) in each place and use the remaining tags for deficits. Relative to V, the additional L¹ charge is at most twice this mass, because outside pairs touching the moved set the old covered board and its rebalanced version coincide. Hence a fully balanced ordered kernel H exists on the rank space with

    ||V−H||₁ ≤ 1,940,000D + 91,648D + 8η₀.

H need not be sorted by the original rank. For comparison with F's rows, only the distribution of H's outmass matters. One-dimensional monotone coupling shows that the decreasing outmass quantile A of W differs from the canonical balanced part outmass quantile A* by at most

    α ≤ (18/7)D + ||V−H||₁ ≤ 24 sqrt(D) + 2,200,000D.

Use the same rank-based canonical rule C as before. Undoing the Ferrers packing with the row-price gap gives ||W−C||₁≤8(D+3α)≤580sqrt(D)+53,000,000D. The representative order is only a witness for the quantile estimate; the selected C itself depends measurably on the input kernel (not on any pivot/representative choice).

## Explicit gap

With coverage e−δ, e=28/43, the actual synchronized host imposes E D≤(43/18)δ in both ordinary cones after thinning. Jensen gives both expected edit errors at most

    η = 580 sqrt((43/18)δ) + 53,000,000 (43/18)δ.

Riemann's [shared-rate inequality](https://github.com/eliottcassidy2000/math/blob/cc7c11fafa3580420c2cbb5807677837dc237399/05-knowledge/results/riemann_erdos592_quantitative_stability_to_overlap_capacity_20261212.md) requires 1/86≤(349δ+449η)/108. At δ=5·10^−12, bound the square root by 346/10^8. This gives η<0.002640 and the right side <0.010976, a contradiction. As before, compactness implies that some finite actual nested host already fails that coverage; no practical size for it is claimed.

## Exact receipt

```js
const dn=5n, dd=10n**12n, tn=346n, td=10n**8n;
const ok=(test,s)=>{if(!test)throw Error(s)};
ok(96n**2n<10n**7n,"degree second moment");
ok(32n*181248n<10n**7n,"high-degree pivots");
ok(4n*16n*(3n*3170n+20100n)<10n**7n/2n,"part census");
ok(1940000n+91648n+8n*20100n+3n<2200000n,"quantile rounding");
ok(8n*3n*24n<=580n&&8n*(1n+3n*2200000n)<=53000000n,"row unpack");
ok(43n*dn*td**2n<18n*dd*tn**2n,"square-root check");
const L=18n*dd*td;
const eta=580n*tn*(L/td)+53000000n*43n*dn*(L/(18n*dd));
ok(86n*(349n*dn*(L/dd)+449n*eta)<108n*L,"capacity contradiction");
console.log("unbalanced orientation and capacity constants checked");
```
