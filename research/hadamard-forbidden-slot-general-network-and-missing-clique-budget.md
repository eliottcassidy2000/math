# How much internal swap weight keeps the ordered and unordered gaps equal?

In the [forbidden-slot quotient](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md), retain k ordered slots among m names, put r=m−k≥1, and charge a general symmetric nonnegative weight graph H on the k slots. Replacements have weight 1. Write γ=λ₂(L_H), zero if H is disconnected. The ordered gap is min(m,r+γ), and the unordered gap stays m.

Proof: the full interchange process is on the join of H and an independent set of size r with all cross weights one. Its one-particle Laplacian, on functions constant on the r spare positions, has nonzero spectrum m and r+λ_j(H) for j=2,…,k. Additional contrast vectors supported among the r spares, if any, have eigenvalue k. Instead, **add every spare/spare edge with weight one**. These swaps vanish on the quotient; in the full one-particle graph the spare contrast rate becomes k+r=m. By the [weighted Aldous theorem](https://arxiv.org/abs/0906.1238), the full interchange gap is then min(m,r+γ), bounding the quotient gap below. Following one fixed name and assigning to it any one-particle eigenfunction constant on spare positions attains the bound. For unordered sets the internal swaps vanish, so this is the Johnson graph: its gap m follows from the same Aldous argument with all slot/slot and spare/spare weights set to one, and the inclusion indicator of one name attains m.

## The missing-clique budget

Suppose internal swaps between a specified set of s slots are forbidden, 2≤s≤k−1, and put t=k−s. The least total internal edge weight that keeps the ordered gap equal to the unordered gap is

    k(k−1)/2 + sk/(2t), if s≤t;
    sk,                  if s≥t.

The formulas agree at s=t. An optimal schedule has weight x=k/t on every cross edge and weight y=max(0,1−s²/t²) on every edge between the other t slots. If t=1 there are no edges of the latter type.

Proof: preserving the gap is exactly the inequality L_H ≥ kI−J. This is convex, so symmetry averaging permits an optimizer with weights x,y as above by edge orbit. Its nonconstant spectra are tx on zero-sum vectors supported on the s-set, sx+ty on zero-sum vectors supported on its complement (when t≥2), and kx on the contrast between sets. Thus x≥k/t, and for t≥2, y≥max(0,(k−sx)/t). Substituting into the objective stx+binom(t,2)y gives a strictly increasing function of x: its slopes, in increasing order, are s(t+1)/2 and st. For t=1 the objective is already strictly increasing. Taking x=k/t yields the two cases. With one forbidden swap and k≥4, the surcharge over the unrestricted trace bound is k/(k−2). At k=6, suppressing all swaps within three slots costs 18 total, and the optimal graph is weight-two K3,3, with no within-slot swaps on either side. This is a structural K3,3 transition at balanced shores, not a numerical coincidence with the planar obstruction.

[Replay](https://github.com/eliottcassidy2000/math/blob/8f88082084ec663fdf987a481491fcf754029855/research/hadamard-forbidden-slot-swap-budget-check.js): 741 exact finite checks of the resulting eigenbasis and budget. The result concerns the abstract repair-graph model, not a prime access or adjacency theorem.
