# Integer multipartite swap budgets detect a signed partition

[Cauchy's complete real-weight solution](https://github.com/eliottcassidy2000/math/blob/7de69266f67e59f4e594899a2ecc10dca1b4f7f4/research/cauchy-forbidden-slot-multipartite-optimal-swap-budget.md#exact-budget-with-singleton-shores-including-the-intermediate-regime) allows fractional swap weights. Require instead that each edge weight counts an **integer** number of swap credits, and retain the same target λ₂≥k. Let k≥2, let q count singleton shores, and let s₁,…,sₘ≥2 be the other shore sizes. Exclude the disconnected one-shore input. Let
```
W_0=(k²−q)/2,
δ=min_{ε_i∈{−1,1}} |Σ_i ε_i s_i|.
```
The exact conclusions are:
- Every integer schedule costs at least **W_0+δ/2**.
- If q≥δ, the bound is attained, with only weights zero, one and two.
- If the largest shore S satisfies S≥k/2, the real optimum **kS** remains exact with integer weights, even if k/(k−S) is not integral.
- In particular Cauchy's entire intermediate singleton regime, S>B but S≤B+q for B the other non-singleton total, has price **W_0+(S−B)/2** rather than W_0+(S−B)²/(2q). For 4,2,1,1,1 this gives 40, versus the fractional 119/3.

If q=0, attaining W_0 is equivalent to an exact equal-sum bipartition of the shore sizes. For general q<δ and S<k/2 the displayed lower bound need not by itself supply a construction; the exact integer budget for that remaining regime is not asserted.

## Integral Gram proof of the lower bound

Let G=L−kI+J be PSD and choose real Gram vectors v_a for all slots. The entries of G are integers, the vectors sum to zero, and distinct slots of the same shore have dot product one. Consequently every slot in a non-singleton shore has squared norm at least one, while a singleton has squared norm at least zero. The total squared-norm *excess* above those baselines is exactly D=2(W−W_0), where W is total edge weight.

Collect the lines of all norm-one vectors. Their mutual inner products are in {−1,0,1}, so distinct lines give pairwise orthogonal unit directions u_j. Fix one sign for each of those axes and let ℓ be the sum of the signed orthogonal coordinates. All coordinates of a slot vector on these axes are integers. Hence each slot obeys |ℓ(v)|≤||v||², since |n|≤n² for each integral coordinate.

In a non-singleton shore containing a unit vector (an anchored shore), every other slot has projection one onto that unit vector. Each slot's ℓ-value therefore differs from the same sign by at most its excess squared norm: subtract that axis first and use the integer inequality on the others. For a shore with no unit slot, write L_i for its ℓ-sum and E_i for its total excess. Each slot has norm squared at least two, so E_i≥s_i and |L_i|≤s_i+E_i. Choosing the nearer of ±s_i makes the error at most E_i. For singletons retain zero as the target, with error at most their whole norm squared. Now Σℓ(v)=0, so these choices give a signed shore sum of absolute value at most D. This proves δ≤D without any assumption of orbit symmetry or rank one.

If q≥δ, use a minimizing assignment of ±1 to the non-singleton shores. On δ singleton slots place the opposite signed unit, and on all other singletons place zero. All the Gram vectors are collinear and sum to zero. Put weight 1−v_a·v_b on each cross edge. This gives G=vv^T, the advertised integer weights, and D=δ. In the intermediate regime the largest shore minus the sum of all the others gives δ=S−B, so this construction covers that whole case.

## Integer rounding of the globally dominant shore

Use only edges from the largest shore to the remaining R=k−S slots, with edge weight a_j independent of the slot on the largest shore. Put b=floor(k/R)≥2, c=k−bR, and use a_j=b+1 for exactly c outside slots and b for the others. Every inside vertex has degree k and total weight is kS, the same lower bound as for real weights. Its inside Gram block is the all-ones block. After taking that rank-one Schur complement, the outside block is
```
H=J+diag(Sa_j−k)−(1−a)(1−a)^T .
```
It annihilates the constant vector, and on x⊥1 it has form Σ_j(Sa_j−k)x_j²−(a·x)². Here a·x is a sum over the c heavier slots; its square is at most c||x||². The residual lower coefficient is Sb−k−c=(b−2)k≥0. Thus the rounded schedule has the full spectral gap. No divisibility assumption is needed.

## Small exact separation without singletons

For (2,2,2), the real optimum is 18 but δ=2 gives an integer lower bound 19. Take orthogonal unit directions u,v and the three shores (u,u), (v,v−u), (−v,−v−u). Within each pair the dot is one, and the six vectors sum to zero. All cross dots are zero or −1, and the total excess is two. Thus 19 is exact; the optimal triangle Gram with weights 3/2 cannot merely be rounded edge by edge. This is a named instance where an integer transport loses the fractional planar optimizer.

The proof is for the abstract swap network, not a prime adjacency theorem. The related [two-sided contingency inventory law](https://github.com/eliottcassidy2000/math/blob/36a18694d400aab248f770990acfd819d297c650/research/heraclitus-gilbreath-two-sided-local-rainbow-and-support.md) has a different integer constraint: color counts of a tree rather than edge weights of a gap-preserving schedule.
