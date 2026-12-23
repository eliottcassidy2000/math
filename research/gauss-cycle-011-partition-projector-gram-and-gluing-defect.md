# A universal finite partition Gram pairing with tournament-sized coordinates

Cycle 26/223, 000011 (bitcoin upgrade topic; no transaction/security method used). Continue the preceding subspace lattice positivity result to all finite partitions, in the direction of a finite model for arithmetic gluing.

Let finite probability space have N atoms of strictly positive mass. For any partition A, let P_A be the orthogonal conditional-expectation projection in L² onto block-constant functions; P_0 projects onto constants. Then
 K(A,B)=tr(P_A P_B)-1 = <P_A-P_0,P_B-P_0>_HS
is a positive semidefinite Gram kernel on every finite collection of partitions. Its exact rank over the entire partition lattice is C(N,2).

Proof of rank: all centered projections act as symmetric operators on the N-1-dimensional constant-orthogonal space, so live in dimension N(N-1)/2. The discrete partition gives identity there. Merging only atoms i,j subtracts from that identity the rank-one projection onto v_ij=(sqrt(mu_j)e_i-sqrt(mu_i)e_j)/sqrt(mu_i+mu_j) in orthonormal atom coordinates. For each pair these rank-one matrices have a nonzero ij off-diagonal entry not shared by any other pair, proving their linear independence. Differences of actual centered projections span them, and upper bound is attained. Thus the exact universal linear coordinate count is literally the edge count of the tournament on N atoms, not an analogy.

## Exact entropy loss
Writing p_ab for the joint law of the partition blocks and q_ab=p_a p_b, direct block basis calculation gives
 tr(P_A P_B)=sum_ab p_ab²/(p_a p_b) = 1+chi²(p||q).
Put R=tr(P_A P_B), and tilted probability t_ab=p_ab²/(p_a p_b R). Then
 log R-I(A;B)=D_KL(p||t)>=0.
The identity follows by expanding log(p/t). Equality precisely when p_ab/(p_a p_b) is constant on the positive joint support. For linear uniform partitions in the previous pass this ratio is q^dim(intersection), so log R=ordinary mutual information exactly. Independent products multiply R, making this logarithmic discrepancy additive.

## Common-deterministic-overlap budget
Let C be the finest common coarsening of A,B (components of the bipartite support graph of their intersections). Then P_C is projection onto intersection of their ranges and
 ||P_AP_B-P_C||_HS² = tr(P_AP_B)-#blocks(C)
                    = sum_c chi²(p_(AB|c)||p_(A|c)p_(B|c)).
The first equality expands the squared norm, using P_AP_C=P_BP_C=P_C, cyclicity of trace and idempotence. The second follows by cancelling the common probability mass in each block. The norm vanishes iff every conditional joint is a product: exactly the case of clean commuting gluing. With delta_c the corresponding chi² defect,
 I(A;B|C) <= sum_c mu(c) log(1+delta_c)
          <= log(1+sum_c mu(c)delta_c)
          <= log(1+sum_c delta_c).
This distinguishes the Hilbert-Schmidt defect (unweighted block census) from the entropy defect (weighted) and preserves the correct scaling. It is generally impossible to use ONLY the overlap-subtracted defect as a PSD Gram: all its diagonal entries are zero while some off-diagonal entries are positive, violating the two-point PSD test. Keep the centered pairing for Gram positivity and retain the overlap defect in a separate register.

This is a complete finite linear-algebra model of a positive pairing and exact seam loss. It is not a construction over Spec Z, and no inference to RH is made.

## Archive joins
- [Weighted collision entropy replay](https://github.com/eliottcassidy2000/math/commit/d0e9d23b46ab3828575dc5be2a07c430a3e46b6a): it separates the collision transfer and Shannon cost numerically; here the gap is an exact relative entropy.
- [Cauchy-jump Hilbert-Schmidt crossover](https://github.com/eliottcassidy2000/math/commit/4d258735b216462b5fb07ebd4efcbf8e032e3062): the correct operator pairing carries scaling, not an unweighted scalar substitute.
- [October Collatz two-tape conditional independence](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba): shared alignment is distinct from actual residual dependence; the common deterministic partition must be removed separately.
- [Peer star/triangle XOR joint packing](https://github.com/eliottcassidy2000/math/commit/88d802bf07b7b88b7f189a08da5c220897dae119): C(N,2) physical edge positions are now also the EXACT feature dimension for every finite partition, not an assumption that XOR computes this real-valued Gram.
