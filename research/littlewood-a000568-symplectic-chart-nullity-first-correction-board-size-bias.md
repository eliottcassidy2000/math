# Chart nullity: exact first correction and opposite board-size-biased limit

Extends Gauss's isotropic chart-kernel census, [Euler's prime-overlap existence criterion](https://github.com/eliottcassidy2000/math/blob/bba71a7a476757b85bdfacc5edd9e8af70445694/research/euler-a000568-prime-overlap-iff-common-shear-kernel.md) and [the extraspecial common shear recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/743301ecab04acf8f3dc6d04179cb36a0de138b6/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md). Fix odd p, d=2m, nondegenerate alternating form ω, choose uniform bilinear C with C−C^T=ω, and K=dim ker C. Let P_j=∏_(i=1)^j(1−p^(−i)), P_∞ similarly.

**Theorem:** Put L_j=p^(−j²) P_∞/P_j². Uniformly in l1 over j,
    Pr_d(K=j) = L_j + p^(−d) L_j [1−(p^j−p)(p^j−1)]/(p²−1) + O_l1,p(p^(−2d)).
Hence the whole limiting nullity law equals that for an unrestricted uniform square matrix, not just its zero-nullity probability. Total variation to the limit has leading term
    p^(−d)(L_0+L_1)/(p²−1).
At p=3 this coefficient is 0.122527579546..., and the exact d=8,12 censuses give scaled TV 0.1225296766..., 0.1225276038....

## Proof

The Gaussian-binomial moment μ_k(d)=E[K choose k]_p is p^(−k²)/P_k · ∏_(i=0)^(k−1)(1−p^(−d+2i)) for 0≤k≤m, zero above m, by Gauss's isotropic incidence count. Put μ_k∞=p^(−k²)/P_k. Invert:
    Pr(K=j)=Σ_(k≥j)(−1)^(k−j) p^binom(k−j,2) [k choose j]_p μ_k.
Expand the moment product as 1−p^(−d)(p^(2k)−1)/(p²−1)+O(p^(−2d+4k)), uniformly for k≤m by second Bonferroni. The l1 norm of the k-th inversion column is ≤C_p p^(k(k−1)/2), since its j-term exponent is k(k−1)/2−j(j−1)/2 and the remaining Gaussian factor is bounded by 1/P_∞. Thus the total inverted error is bounded by C_p p^(−2d) Σ_k p^(−k²+k(k−1)/2+4k), which converges. The omitted tail k>m of the constant and linear terms decays superexponentially in d, so it is O_p(p^(−2d)) as well.

Write k=j+l. The generating transform of μ_k∞ is
    F_j(z)=(p^(−j²) z^j/P_j) ∏_(i≥j+1)(1−z p^(−i))
by the elementary Euler product expansion (the kth summand before z^k is the signed inversion coefficient times μ_k∞). F_j(1)=L_j; F_j(p²) vanishes for j=0,1, and its ratio to F_j(1) for j≥2 is p^(2j)(1−p^(−j))(1−p^(−j+1))=(p^j−1)(p^j−p), also zero at j=0,1. The inverse linear correction is (F_j(1)−F_j(p²))/(p²−1), proving the formula. Positive corrections occur precisely at j=0,1; all coefficients sum to zero, giving TV. The uniform random square matrix has μ_k(n)=[n choose k]_p p^(−nk)→μ_k∞, so the same dominated inversion gives its whole limiting law.

## Board-size-biased reversal

Under uniform charts K is typically O(1) as d→∞. Instead sample uniformly from pairs (chart, prime common invariant tournament board). Then K=m with probability 1−O_p(p^{O(m²)}2^(−(p−1)²p^(m−1)/2)).

Common board count B(d,k)=2^((p^d+(p−1)p^k−1)/2) from the shear census. At k=m, almost all common boards are prime: any nonprime translation-invariant tournament admits a nontrivial subgroup-coset module partition. For subgroup dimension s in the ambient d+1 additive dimensions, at most 2^((p^s+p^(d+1−s)−2)/2) boards admit it even without shear. This is ≤2^((p^d+p−2)/2) for 1≤s≤d. Union bound over ≤p^{O(d²)} subspaces gives nonprime fraction at most p^{O(d²)}2^(−(p−1)(p^m−1)/2). The number of maximal-kernel charts is N_m=p^{m(m+1)/2}∏_(i=1)^m(p^i+1) (Lagrangian kernels cannot be larger), fraction p^(−m²)∏_(i=1)^m(1+p^(−i)). Yet B(d,m−1)/B(d,m)=2^(−(p−1)²p^(m−1)/2), which beats the entire p^{O(m²)} chart inventory. Therefore the count of chart–prime-board pairs is N_m B(d,m)(1+o(1)), essentially all maximally isotropic charts. No unlabeled count inferred.

## Three archive routes

- [December random two-vertex full gcd-chain profile](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/fermat_random_two_vertex_full_gcd_chain_profile_20261212.md) recovers an entire chain distribution from nested incidence moments rather than one nonsingularity read.
- [October symplectic Frobenius transvection transport](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/overnight_rank_return_20261029/symplectic_frobenius.py) retains the marked symplectic form during chart change. Here isotropic kernel restrictions enter the chart census first.
- [December padded CRT occupancy spectrum](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/shared_crt_gram_occupancy_lattice_padding_erdos_20261212.md) retains occupancy and actual fiber size separately; size-biasing reverses the typical chart here.
