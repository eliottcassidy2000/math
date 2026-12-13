# The additive seam has its exact minimum at every rank r≥6

Let q=2^r, assign a covector L_x to every x∈F₂^r, and count xy bad exactly when (L_x+L_y)(x+y)=0. Then for every r≥6 the unrestricted minimum is
```
M0(q) = 8 binom(q/8,2) = q(q/8−1)/2.
```
Every minimizing mask has eight parallel affine (r−3)-flats with exactly the within-flat edges bad. For every r≥15 the **next attained** cost is M0(q)+3q/8. This is a theorem on finite binary covector boards, not a statement about primality or arbitrary tournament gluing conventions.

The small ranks 6–14 are the published exact results: [64](https://github.com/eliottcassidy2000/math/commit/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90), [128](https://github.com/eliottcassidy2000/math/commit/9fe8953faf958c594d4587bde420f9830d71384f), [256 through 2,048 with citations](https://github.com/eliottcassidy2000/math/commit/4dedd6788c8f6cb16c7c88d690c83f231d8a3097), [4,096](https://github.com/eliottcassidy2000/math/commit/27daec1316535c8882ed88331f9bede94e029e80), [8,192](https://github.com/eliottcassidy2000/math/commit/3302158a54a2620486183bda81fb96e3a3d85236), [16,384](https://github.com/eliottcassidy2000/math/commit/168799a9345b0573082f0b4832ea199c5ed78705). The optimal-mask rigidity at 64–128 is [recorded here](https://github.com/eliottcassidy2000/math/commit/df579691a2e7b306dc18b9409ca55a99429de0e0). The finite seed for the induction is [Erdős's gap cascade](https://github.com/eliottcassidy2000/math/commit/16a8b2f0a435f19ebfb0b456dcbb91914f218460): at 32,768 rows the minimum is 67,092,480, and the next attained cost is 67,104,768. I reran the exact certificate (raw no-optimal-half lower bound 67,108,182, with the displayed coupled-rectangle signatures at ranks 12, 13 and 14).

## The exact gap is a self-propagating threshold

Assume an exact minimum and next-cost gap of the stated form at q/2. If the new board has an optimal affine half, the [matched-half join and one-row gap](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) apply: the minimum is at least M0(q), equality is precisely the rigid matched mask, and a strict departure costs at least another 3q/8. The proof uses the same eight-phase code for each even fiber size. The three-bit pullback on the full board attains M0(q), and changing one row's covector by a form nonzero on the common fiber direction toggles q/2 edges, of which q/16 were previously bad. Thus M0(q)+3q/8 is attained.

It remains to exclude boards with no optimal affine half all the way through that second cost. Every affine half then costs at least
```
H = M0(q/2) + 3(q/2)/8 = q²/64 − q/16.
```
Write M for the full cost and m_d for direction d's bad-pair count. For any nonzero d, sum the costs of the q affine hyperplanes with normals n satisfying n(d)=1. Every edge not parallel to d appears in q/4 of these hyperplanes and all parallel edges appear in none. Consequently
```
M ≥ 4H + m_d.
```
Choose an occupied direction and one bad edge uv parallel to it; there is such an edge because H>0. Write D_u,D_v for bad degrees. Each of the q/2−1 two-planes through uv needs another bad edge by plane parity. These additional edges are distinct across planes and are either incident to u or v or parallel to uv. There are at most D_u+D_v+m_d−3 of them. Therefore D_u+D_v+m_d≥q/2+2.

There are q/2−1 affine hyperplanes avoiding both u and v. A disjoint parallel bad edge is counted in q/4 of those hyperplanes, a disjoint nonparallel one in q/8. To see the nonparallel count, the normal must vanish on both edge directions and be nonzero on a vector joining one endpoint of each edge. These three vectors are independent for disjoint nonparallel edges over F₂; dependence would identify endpoints. The parallel case has two independent constraints. Hence their summed cost is (q/8)(M−D_u−D_v+m_d), and is at least (q/2−1)H. With integer rounding:
```
K = ceil[8(q/2−1)H/q] = 4H−q/8+1,
M + 2m_d ≥ q/2 + 2 + K = 4H + 3q/8 + 3.
```
This occupied-edge incidence was used at rank 7 in [Littlewood's proof](https://github.com/eliottcassidy2000/math/blob/1165a46dcff0ec62325d4571e62e7ea401d821fa/research/additive_seam_exact_128_sum_free_empty_directions.md), but neither his cap theorem nor a clique recursion is needed here. Adding twice the first inequality to the second cancels m_d, giving
```
M ≥ 4H + q/8 + 1 = M0(q) + 3q/8 + 1.
```
Thus both the optimum and the attained second cost force an optimal affine half. Parity even strengthens the displayed strict bound by one, though it is not needed. This reuses the exact attained gap at every doubled rank, with no new scan. Average half cost alone is too weak; using the incidence at a *specific occupied edge* is what preserves the full gap.

For example, 65,536 rows have first and second costs 268,402,688 and 268,427,264; 131,072 rows have first and second costs 1,073,676,288 and 1,073,725,440; 262,144 rows have first and second costs 4,294,836,224 and 4,294,934,528.
