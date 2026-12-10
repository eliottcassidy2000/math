# The mixed critical carry rule has an exact sampling law

December 10, 2026. [Euler's first-carry rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796888816000059) determines which shells are attained by mixed tame powers. Its stronger probability analogue does not stop at the first carry: every scale contributes a uniform packet, and the packets are disjoint in input space even when their output balls overlap. It also handles shifts not equal to the germ orders, such as the [square at depth three](harmonic_simplex_bad_prime_critical_disc_unfolding_20261210.md).

Fix independent Haar z_i in Z_p and
    S=Σ_i p^(b_i) u_i z_i^(e_i),
where b_i≥0, e_i≥1 with p not dividing e_i, and u_i units. For k≥0 put
    m_i(k)=max(0,ceil((k−b_i)/e_i)),
    I_k={i : b_i+e_i m_i(k)=k},
    w_k=p^(−Σ_i m_i(k)−|I_k|).
For c in F_p let N_k(c) count tuples x∈F_p^(I_k), excluding the all-zero tuple, with Σ_i bar(u_i) x_i^(e_i)=c. If I_k is empty all counts are zero.

For each k,c there is an exact packet of mass w_k N_k(c), uniform on p^k c+p^(k+1) Z_p. The law of S is the sum of these packets over k,c. At a nonzero target with valuation l and leading digit c, its Haar density is therefore
    D(l,c)=p^(l+1) w_l N_l(c) + Σ_(0≤k<l) p^(k+1) w_k N_k(0).
Equivalently, the probability of the specific leading-digit shell (l,c) is
    w_l N_l(c) + Σ_(0≤k<l) p^(k−l) w_k N_k(0).
This is the full local law on the sampled charts, rather than an image or ambient Haar fraction. The values at the singleton zero do not matter.

## Partition by the first valuation seen in the input

Except for a null event, k=min_i(b_i+e_i v_p(z_i)) is finite. The condition that this minimum be at least k means z_i=p^(m_i(k)) y_i with independent Haar y_i after conditioning, and has the product mass p^(−Σ m_i(k)). For i not in I_k its term vanishes modulo p after dividing by p^k. The minimum is exactly k iff at least one of the active residues y_i mod p is nonzero. Specifying those |I_k| residues multiplies the probability by p^(−|I_k|).

Fix such a tuple, choose a nonzero active coordinate, and condition on all other coordinates. The derivative in that coordinate of S/p^k is a unit. On its specified disc, the output is an isometry after input and output are both rescaled by p. Consequently the output is uniform on the specified residue class. This proves the packet law without counting any representation twice. In particular a first marked zero produces an entire deeper ball as in the support theorem, but subsequent marked zeros can increase the density on parts of that ball.

## A finite rational law for the output valuation

Let V=v_p(S), and set L=lcm_i e_i, A=Σ_i L/e_i, b=max_i b_i. For k≥b, I_(k+L)=I_k, N_(k+L)=N_k and w_(k+L)=p^(−A)w_k. Write N_k(*)=Σ_(c≠0) N_k(c). The exact probability generating function is
    E[T^V]=Σ_(k≥0) w_k T^k [N_k(*) + N_k(0)·(1−1/p)T/(1−T/p)].
Split the sum at b and replace the infinite tail by one L-block divided by 1−p^(−A)T^L. The period concerns where the scaled packets are created; it need not be the period of the density after their overlaps are added.

For Euler's test p=7 and S=7²x²+7³y³, k=6 is the first marked zero. At that scale m=(2,1), I={1,2}, w_6=7^−5 and N_6(0)=6: x²=1 and y³=−1 are the only nonzero possibilities. At k=7 no slot is active. Thus the whole valuation-seven shell gets its probability from the first carry, with total mass 36/7^6, split equally among the six unit digits. It is attained despite having no direct source packet at its own valuation.

## Sharp L^q threshold from the packet law

Put σ=Σ_i 1/e_i. For k≥b each nonzero density factor p^(k+1)w_k has size comparable to p^((1−σ)k), since the rounding errors and the active count are bounded. All comparability constants may depend on the fixed chart. On any active scale at least one nonzero leading digit receives a packet (set every slot except one active slot to zero).

* If σ<1, the density is O(p^((1−σ)l)) on every depth-l shell, by the geometric sum in the formula. It is also at least a fixed multiple of that size on one digit class at an unbounded arithmetic progression of depths (choose any one slot). Since a digit class at depth l has Haar mass p^(−l−1), for finite q≥1 the law has L^q density exactly when q(1−σ)<1; equality diverges. The density is unbounded.
* If σ>1, the accumulated carry terms sum geometrically, so the density is bounded.
* If σ=1, the density is bounded if every recurring N_k(0) vanishes, and otherwise grows linearly in l up to bounded errors, with a strictly positive slope on every sufficiently deep shell. In the latter case the recurring zero terms form a nonnegative periodic sequence, and subtracting its mean leaves bounded partial sums. Either way the density is in every finite L^q.

For a positive mixture of finitely many such charts at different centers the finite L^q threshold is the worst threshold of an individual chart, as norms cannot cancel. This is a spatial counterpart to the [signed frequency-window calculation](https://github.com/eliottcassidy2000/math/commit/6d85a01eb65cfecb99ded44ce7103e63e8929aaa), which retains phase information not needed to decide the positive-law integrability threshold.

## Scope

Any tame critical chart with an exact Haar-preserving power normal form fits the result. The offsets b_i may be unequal even when the exponents coincide, and the same theorem allows a locally affine unfolded chart (e_i=1). Translate by the sum of the actual critical values before combining charts; different center ledgers can then be added as positive measures. No conjectural distribution over globally bounded integral points is used.
