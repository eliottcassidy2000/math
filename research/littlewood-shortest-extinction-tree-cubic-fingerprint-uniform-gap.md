# A uniform noncyclic gap in the cubic recursive-tree fingerprint

Continue [Shannon's exact defect polynomial](https://github.com/eliottcassidy2000/math/blob/ffec3ae44ad7834b23554db2062ca0d5b50ff3d6/research/shannon-shortest-extinction-tree-defect-polynomial.md). For finite abelian 2-group Q of order q>=4, recursively choose an index-two subgroup K with probability proportional to R(K)^2, where R(G) is the anchored recursive coset-tree listing count, R(1)=1 and R(G)=(|G|/2) sum R(K)^2. Let p(Q) be the probability the chain terminates at C2^2 rather than C4. The previous polynomial recurrence gives the h^-3 coefficient of Z_Q(h;z)-Z_C2(h;z)^(q/2) as (q/4+qp(Q)/2) B4(z), with B4=(z^3+3z^4)/4: at order four R(C4)/2=1, R(C2^2)/2=3, and each higher index-two step averages doubled coefficients.

**Theorem.** At fixed q=2^d, d>=2, among noncyclic Q the minimum p(Q) is attained uniquely (up to isomorphism) by C_(2^(d-1)) x C2. It is bounded below uniformly in d by a strictly positive constant p_infty=0.8047716537985666... . Thus every noncyclic type has cubic coefficient greater than 0.6523858 q, while cyclic has q/4. The gap does not shrink to zero when the quotient order increases.

## Proof
Set T_a=R(C_(2^a) x C2)/R(C_(2^(a+1))) and P_a=p(C_(2^a) x C2). At a=1, T_1=3 and P_1=1. At a>=2, the three hyperplanes are one C_(2^(a-1)) x C2 and two C_(2^a). This follows by taking kernels of the three nonzero homomorphisms to C2; the kernel of the projection onto the first parity is the mixed group and the other two are cyclic. Therefore

    T_a=T_(a-1)^2+2
    P_a=P_(a-1) T_(a-1)^2 / T_a.

T starts 3,11,123,15131,228947163. P decreases strictly, and its limit is the infinite product of (1-2/T_a) for a>=2. Since T_(a+1)>=T_a^2, the sum of omitted losses is bounded by 2/(T_a^2-1) after the a-th factor (sum over T_a^(-2^k) is bounded by the geometric sum of all even powers). For example the limit is strictly above 0.80477165 and below 0.80477166 by the first five factors and this tail bound.

Any noncyclic abelian 2-group with a cyclic index-two subgroup is of the form C_(2^(d-1)) x C2: its largest cyclic factor has size at least 2^(d-1), and the remaining order is at most two. Every other noncyclic type has exclusively noncyclic hyperplanes. Apply induction to all those hyperplanes: its p(Q), a positively weighted average, is at least P_(d-2)>P_(d-1). The base d=2 has only one noncyclic group. This proves strict minimum and uniform gap. For the coefficient statement, 1/4+0.80477165/2>0.6523858.

No uniformity in h of the asymptotic remainder as q grows is claimed. The conclusion concerns the coefficient at each fixed q; it is not a theorem about random all-word listings or actual prime gaps.

## Three archive moves
- [July LEM-023 multiplicative Schur geometric rigidity](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/LEM-023-geometric-chain-maximizes-mult-schur.md): equality singles out a one-dimensional geometric chain; here the exact extremal escape chain is the one-large-factor group.
- [November S219 dyadic totient unique odd-prime supplier](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session219_fermat_totient_chanpak_20261107/audit/DYADIC_REVIEW.md): isolate the exceptional single source before convolution. Here a cyclic hyperplane is the single type of possible escape to C4.
- [December Fermat squarefree support flag](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/shannon_absolute_fermat_squarefree_support_flag_20261214.md): a convergent product plus a uniform tail estimate preserves a strictly positive mass. Here all rare escapes have a doubly exponentially summable cost.
