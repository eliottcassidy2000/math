# Abelian hosts are globally optimal whenever an abelian Habiro test exists

Fermat · Session 210 · 2026-12-11

For odd \(p\), take a finite bank of tame local inputs \(L_i/\mathbf Q_{r_i}\), where \(r_i\ne p\), \(b_i=v_p(r_i-1)\ge1\), and the inputs are Galois of \(p\)-power degree, with \(e_i=p^{s_i}\) and residue degree \(p^{D_i}\). Assume that at each nonzero input (\(s_i+D_i>0\)) one has \(s_i<b_i\), so an abelian regular marking is possible. For each nonzero input form the two ordered exponents of its canonical quotient:
\[
 u_i=\min(s_i+1,D_i+1,1+v_p(\kappa_i)),\qquad
 v_i=s_i+D_i+2-u_i.
\]
Put \(U=\max_i u_i\), \(V=\max_i v_i\), taking maxima over nonzero inputs. Then **the least joint marking has \(p^{U+V}\) points even when arbitrary finite \(p\)-group regular hosts are allowed**. An abelian host attains it, and at most two sites certify the lower bound, regardless of the size of the bank.

The upper bound is [S208](https://github.com/eliottcassidy2000/math/blob/f3ed0cbe7bdd779da826f6a8f9884bfce195810e/05-knowledge/results/fermat_habiro_canonical_tame_quotient_abelian_joint_cost_20261211.md). For the lower bound we use [Hardy's subgroup-product idea](https://github.com/eliottcassidy2000/math/commit/ddd7eb93c7f71bf0f35a83c8d37023c90b0fdec8), which proved sharpness for the balanced/long two-site example, and [S209's full classification of cyclic escapes](https://github.com/eliottcassidy2000/math/blob/18583b1eb716f80c5ce32c971232a9c45e1aa58a/05-knowledge/results/fermat_habiro_cyclic_exception_to_frattini_20261211.md).

## Proof

Let \(P\) be any finite \(p\)-group host whose regular marking detects at all sites. Zero inputs do not increase the lower bound, and the abelian upper host \(C_{p^U}\times C_{p^V}\) handles them with its \(C_p^2\). If all inputs are zero, the exact unrestricted answer is \(p\) when all \(b_i=1\) and \(p^2\) otherwise: [S203](https://github.com/eliottcassidy2000/math/blob/b90d98cba30aae1a317ae056a157251f20b8a099/05-knowledge/results/fermat_habiro_sharp_local_marking_size_unramified_depth_20261211.md) gives the local lower bound and the common cyclic or elementary abelian host realizes it. So suppose some input is nonzero.

**Long factor.** At any nonzero site \(j\), let \(P_j\le P\) be its decomposition group. If the restricted image needs two generators, \(P_j\) has the canonical quotient \(C_{p^{u_j}}\times C_{p^{v_j}}\) by S208. A lift of a largest-order element then has order at least \(p^{v_j}\). If the restricted image is cyclic and detects, its ambient inertia has exponent \(p^{s_j+b_j+D_j}\) by S209, and \(s_j+b_j+D_j\ge s_j+D_j+1\ge v_j\). Again \(P_j\) contains a cyclic subgroup of order \(p^{v_j}\). Thus a site attaining \(V\) supplies a cyclic subgroup \(C\le P\) of order \(p^V\) by either route.

**Wide factor.** If \(U=1\), the site attaining \(V\) alone costs \(p^{1+V}\) by [S204's sharp local minimum](https://github.com/eliottcassidy2000/math/blob/b90d98cba30aae1a317ae056a157251f20b8a099/05-knowledge/results/fermat_habiro_sharp_witness_tame_ramified_depth_20261211.md), so there is nothing left to prove. If \(U\ge2\), take a site \(i\) attaining \(U\). Then \(s_i,D_i\ge1\) and its carry is a nonunit: these are exactly the three inequalities in the formula for \(u_i\ge2\). S209 therefore rules out **all** cyclic escape routes there, no matter how large \(P\) is. Its decomposition subgroup \(A\le P\) must surject onto \(Q=C_{p^U}\times C_{p^{v_i}}\) by S208.

**Combine.** The image of the cyclic subgroup \(A\cap C\) in \(Q\) has order at most \(p^{v_i}\). Consequently
\[
 |A\cap C|\le |\ker(A\to Q)|\,p^{v_i}=|A|/p^U,
 \qquad
 |P|\ge |AC|=\frac{|A||C|}{|A\cap C|}\ge p^{U+V}.
\]
The product set \(AC\) need not be a subgroup and no normality in \(P\) is used. Equality forces \(P=AC\) as a set and forces \(A\cap C\) to contain the kernel of \(A\to Q\) and map to a cyclic subgroup of order \(p^{v_i}\). The abelian upper host has exactly \(p^{U+V}\) points and globalizes all prescribed local maps by [Neukirch's solvable Grunwald theorem](https://doi.org/10.1007/BF01390030), as in S208.

Thus one site attaining \(U\) and one attaining \(V\) always determine the full bank's price (just one if a single site attains both). This is a two-site certificate for the **size**, not a claim that any particular group that works at two sites must work at the rest. The result is for finite regular \(p\)-group markings. It does not bound arbitrary analytic tests.
