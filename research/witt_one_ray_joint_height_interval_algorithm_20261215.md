# Joint Witt height on one unobserved prime ray is a short interval computation

[Three marks beat pairwise height feasibility](https://github.com/eliottcassidy2000/math/blob/583df0d896da81e207c0f6a691f347037f8e99f0/research/mc3_hidden_ghost_joint_projection_and_three_mark_height_obstruction_20261215.md). [The supplied-mark ray criterion](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md) decides whether a given tuple lifts. Neither requires searching the exponentially many integers in an interval. Here is an exact constructor for the single-ray case, including the pairwise counterexample.

## Common frame
Let q be an unobserved prime, and mark u q^e_i on one q-ray, q∤u, e_0<...<e_(k−1). Suppose the other reports and the ring's congruences give exactly
`x_i ≡ r_i mod M, gcd(q,M)=1;  x_(i+1) ≡ x_i mod q^(e_i+1).`
This is the usual finite prime-power bank excluding q when all marks are invisible and the reports admit an integer lift: every watched prime ℓ has the same valuation v_ℓ(u) at every mark, hence M is the same product of ℓ^(v_ℓ(u)+1). Any two distinct marks on this ray differ by a power of q only, so the other rays introduce no extra pair constraints. A composite bank with moving marginal moduli need not have this frame.

Specify integer intervals [L_i,U_i] for the x_i. Write x_i=r_i+M y_i. Then y_i lies in the single integer interval
`I_i=[ceil((L_i−r_i)/M), floor((U_i−r_i)/M)]`.
Set m_i=q^(e_i+1) and define z_i=x_i M^(-1) mod m_i. The allowed residues of z_i are the reduction of the single translated interval I_i+ r_i M^(-1), hence a circular arc A_i (possibly empty or the full circle). The inverses computed at different depths agree on reduction. The link test is simply z_(i+1) mod m_i=z_i.

## Exact recursion and recovery
Set S_(k−1)=A_(k−1). For i descending, use
`S_i=A_i ∩ (S_(i+1) mod m_i)`.
S_i consists exactly of the bottom residues of affordable suffixes. The empty set is failure. Otherwise choose any z_0 in S_0 and successively a z_(i+1) in S_(i+1) reducing to the previous choice. In an interval [l,h] of that set use l+((z_i−l) mod m_i) if it does not exceed h. Finally take the first y_i in I_i congruent to z_i−r_i M^(-1) mod m_i and set x_i=r_i+M y_i. This recovers one joint integer tuple. The ray criterion then proves it lifts with the original reports; the algorithm need not expand a whole cycle list.

Projection sends a circular arc to a circular arc or to the full circle, so projection and union do not increase the number of connected components. Intersecting with one circular arc removes one contiguous complementary arc and can split at most one old component. Thus each S_i has at most k−i circular components. Using ordinary intervals split at zero adds at most one piece. Each step sorts/merges O(k) integer intervals or intersects sorted lists. Thus O(k² log k) endpoint operations plus modular inversions suffice, polynomial in the explicit modulus and endpoint bit lengths. This is not an assertion about moduli supplied only as succinct exponents.

Uniform height can be minimized by binary search. A feasible upper bound is floor(M m_(k−1)/2): independently take the centered CRT representative satisfying x_i≡r_i mod M and x_i≡0 mod m_i. This makes every q-edge compatible. For marks (1,3,9), M=7 and residues (3,2,4), the threshold is 10, not the pairwise threshold 5. The replay also checks 17,100 interval instances against enumerating bounded integer tuples.

This computes a joint budget where singleton/pairwise minima fail, but it is a one-ray result. It does not decouple multiple omitted rays sharing a mark, and it does not presume that Project 11's chosen cofactor has this same feasible-set geometry. Compare the [abstract-structures mixed Witt joint-height entry](https://github.com/eliottcassidy2000/abstract-structures/commit/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb).

## Released pivot: a positive shared budget when the integer inputs really are fixed
[Released M42316](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M42316.lean#L46-L68) chooses the quotient with zero tail, described in the [exact tail-kernel crosswalk](https://github.com/eliottcassidy2000/math/blob/383d48e8c267a28cb201806f14c7c2a1283933a2/research/project11_binary_form_truncation_exact_quotient_tail_kernel_20261215.md). Fix **integral** h,F, with h(1,y)=a+sum_(i≥1)h_i y^i, a≠0, F(1,y)=sum f_j y^j. If q_j are the first k coefficients of F/h, define z_j=a^(j+1)q_j. Then
`z_j=a^j f_j−sum_(i=1)^j h_i a^(i−1) z_(j−i)`.
All z_j are integers. Put A=|a|, T=sum_(i≥1)|h_i|, F_* = max_(j<k)|f_j|. Induction gives |z_j|≤F_*(A+T)^j, since the contribution from the sum is bounded by F_* T(A+T)^(j−1), and A^j≤A(A+T)^(j−1). Therefore the **entire** retained quotient packet a^k Q_1 has each coefficient bounded by F_*(A+T)^(k−1) and reduces to the corresponding scaled field packet at every p∤a. The power k is sharp as a universal clearing denominator: h(1,y)=a+y, F(1,y)=1 has q_(k−1)=(−1)^(k−1)/a^k. These can be rehomogenized in the original degree setting. Combined with the [source-frame powered-head lift](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f7e10e756dcbee63f8f2bcbc18a3068a6029c60b), this gives a jointly bounded packet when the two input rows are fixed. In the substantive released application the auxiliary h is chosen over the selected field; the estimate does not provide a common integral choice of h.

The fixed-input bound was [also independently recorded](https://github.com/eliottcassidy2000/absolute-shtuka/blob/05dbe87fc2049d0f98cbcde17480b0e3922598e6/sources/project11-m42316-short-quotient-cap-companion-module.md), with a separate short-cap test. [Replay](https://github.com/eliottcassidy2000/math/commit/88b40cd0dec5b20e6fc15bee1b679cbbb63883c4).
