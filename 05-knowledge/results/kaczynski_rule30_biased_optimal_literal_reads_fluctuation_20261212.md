# Rule 30's OR mask: optimal biased reads and an exact fluctuation law

2026-12-12. Extend [Shannon's characteristic OR-mask fibers](shannon_rule30_characteristic_or_mask_renyi_fibonacci_20261212.md) and [Euler's fair-input endpoint rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797049885961459). This is the cost of optimal *literal coordinate* reads given one mask. The two-mask exact inverse and its erasures are separate interfaces, as in [Hadamard](hadamard_rule30_two_masks_exact_inverse_20261212.md) and [Euler's single-erasure calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049996552629).

Give the input row iid ones with probability p∈(0,1), zeros with probability q=1−p, and put λ=q/p. The optimum expected coordinate-read density is
```
                       μ = p²(1+pq).
```
On the fair row this is 5/16 as before. The optimized read count on a width-w iid ring, centered by μw and normalized by √w, has a nondegenerate normal limit. In the fair case the variance constant is exactly **125/256**. The generating function below gives the exact law at finite ring widths and the general biased variance. We do not assume later finite-ring rows are iid. On the infinite line the biased statement is about a row sampled iid at the time the mask is read, not invariance of a biased law under Rule 30.

## Every weighted free interval is solved optimally from an endpoint

Each interval left by the OR mask has conditional law of independent sets of a path (the chosen vertices are hidden zeros), with weight λ per chosen vertex. Let W_n be the total weight and C_n the minimum total weighted cost over the path. Put W_(-1)=W₀=1 and W_n=W_(n−1)+λW_(n−2). The endpoint policy has C_(-1)=C₀=0 and
```
                C_n=W_n+C_(n−1)+λ C_(n−2).
```
It is optimal for every n and every λ>0. In fact querying any strictly interior point having l≥1 sites on the left and r≥1 on the right costs an exact excess
```
                       λ² W_(l−2) W_(r−2)
```
in weighted total, provided subsequent queries are optimal. To see this, induct on interval size. The weighted expected continuation cost after the interior query is the sum
```
 C_l W_r + W_l C_r + λ(C_(l−1)W_(r−1) + W_(l−1)C_(r−1)).
```
Subtract the endpoint continuation C_(l+r)+λ C_(l+r−1). As a function of r the difference obeys the homogeneous W recurrence, since the forcing terms cancel by W_(l+r+1)=W_l W_r+λ W_(l−1)W_(r−1). At r=0 the difference is zero, and at r=1 it is λ²W_(l−2). This proves the formula and the strict comparison. Independent intervals cannot improve upon these individual optima by interleaving: conditioning on all other intervals only supplies external randomization, and the interval's own unresolved law remains its weighted independent-set law.

Write R_n(u) for the sum of u^(query count) over weighted assignments of an n-site interval. The endpoint algorithm satisfies R₀=1, R₁=u(1+λ), R_n=u(R_(n−1)+λR_(n−2)) for n≥2. In particular
```
             F(z,u)=Σ R_n(u) z^n = (1+uλz)/(1−uz−uλz²).
```
Every optimal query strategy has the same conditional cost law: in an unresolved path, the two endpoint queries have identical distributions of the next unresolved length. The strict excess prohibits an interior query. Endpoint choices depending on readings from other intervals cannot change this transition law.

## Exact joint cycle law and mean

Successive zero-marked OR edges are renewal points. At a zero mark the two input sites are zero, and the unseen suffix is iid. A gap of length 1 comes from another zero; a gap of length 3 uses the sequence 100; every gap of length n+4 has two forced ones, two new fixed zeros, and n free path sites. Thus if L is the gap length and R its optimal read reward,
```
 G(z,u)=E[z^L u^R] = qz + pq²z³ + p²q² z⁴ F(pz,u).
```
The mean gap is 1/q², by the zero-edge density or by differentiating G. Also F_u(p,1)=(1+pq)/q⁴, giving μ as stated. For widths w≥4 the **exact ring probability generating function** is
```
 [z^w] ( z G_z(z,u)/(1−G(z,u)) )
                + p^w u [ R_(w−1)(u)+λ R_(w−3)(u) ].
```
The logarithmic derivative counts each cycle with at least one zero by marking a zero, ordering its gaps, then unmarking: for s gaps the factor is w/s. The extra term is the all-one mask. Query a first site in its independent-set cycle, whose two outcomes leave respectively w−1 or w−3 free path vertices. Rotations are counted as labeled ring positions throughout. An exhaustive check compared this expression with enumeration at widths 4–10 for p=1/4,1/2,3/4 and u=1/2,1,2 (63 comparisons).

## Fluctuations and exact fair constant

The gap law has exponential moments in a neighborhood of zero for fixed p. The [renewal-reward CLT](https://www-leland.stanford.edu/~glynn/papers/1993/GW93.pdf) gives the variance constant
```
            σ² = E[(R−μL)²]/E[L].
```
It is positive: gaps of length one have zero reward and occur with positive probability, whereas μ>0. Coupling a ring with an iid line changes only the gaps meeting an end, whose total length has an exponentially decaying tail uniformly in w. Thus the same centered √w-limit holds on the iid ring. One may also obtain the ring CLT directly from the exact generating function: near u=1 the simple positive root ρ(u) of G(ρ(u),u)=1 is inside the pole of F, and is the unique nearest root at u=1 (the gap support is aperiodic). Its residue contributes ρ(u)^(-w) with prefactor one. The second term and further poles are exponentially smaller in a fixed complex neighborhood after shrinking it. Implicit differentiation gives the same mean and variance.

For p=q=1/2 the derivatives of G give
```
    E[L]=4, E[R]=5/4, E[L²]=36,
    E[R²]=35/4, E[LR]=33/2.
```
Hence σ²=125/256. The result isolates the typical fluctuations of the minimum-mean literal read count, not the Shannon information fluctuation or the worst-case-per-mask query count. The latter still concerns a different objective (and at fair input averages 13/32 per site).
