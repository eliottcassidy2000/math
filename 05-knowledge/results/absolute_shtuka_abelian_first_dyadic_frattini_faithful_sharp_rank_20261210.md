# One gluing bit is optimal for the first-layer abelian dyadic comparison

December 10, 2026. Completes the abelian case of the [Frattini rank problem](absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md) at the exceptional first dyadic layer. The [cyclic rank calculation in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796899211040549) has a short modular proof; for at least two generator axes the rational lower bound is attained, with just one gluing bit regardless of how many higher-order factors are present.

Let \(G=\prod_{i=1}^r C_{2^{e_i}}\), \(e_i\ge1\), and \(I=\{i:e_i\ge2\}\). Let \(E\to\mathbb Z_2\) be a finite free augmentation extension, split on every proper subgroup. Require no G-fixed augmentation-one frame mod 2 and require faithful action of \(\Phi=2G\) on \(E/2E\). The exact least **total** rank is
\[
\begin{cases}
2,&r=1,\ I=\emptyset,\\
2^{e_1-1}+3,&r=1,\ e_1\ge2,\\
2^r+r-1+\displaystyle\sum_{i\in I}2^{e_i-1},&r\ge2 .
\end{cases}
\]
In the third line, if \(I\ne\emptyset\), an optimal extension needs some integral gluing between the rational \(\Phi\)-fixed and complementary parts, and **one bit is sufficient**.

## One cyclic direction necessarily costs an extra rank

Put \(G=C_{2^e}\), \(e\ge2\), with generator g and \(m=2^{e-1}\). On \(E/2E\) write \(N=g-1\), a nilpotent operator. Faithfulness on \(\Phi\) implies \(g^m\ne1\) there, so \(N^m\ne0\): a Jordan block of length at least \(m+1\) is required. On the other hand the augmentation mod 2 kills \({\rm im}\,N\) since it is invariant, and kills \(\ker N\) since there is no fixed frame. Proper-subgroup splitting gives an augmentation-one vector killed by \(g^2-1=N^2\). In a Jordan block of length at least three, \(\ker N^2\) lies in \({\rm im}\,N\). A block of length one lies in \(\ker N\). Therefore the augmentation-one vector forces a **separate block of length exactly two**, giving rank at least \(m+3\).

For equality, take the inflated rank-two essential extension from \(C_2\) and add the zero-augmentation detector lattice
\[
            \mathbb Z_2[X]/((X-1)(X^m+1)),
\]
with g acting by X. The polynomial divides \(X^{2m}-1\), and mod 2 it is \((X-1)^{m+1}\), so \(g^m-1\ne0\) on it. A cyclic 2-group is detected faithfully if its single order-two element is detected. This is the same optimal construction as the seminar calculation, with a Jordan-block lower bound not requiring any integral-order classification.

## Several generator directions: one common half-vector suffices

The lower bound for \(r\ge2\) is the rational sum from the [Frattini comparison](absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md): the saturated \(\Phi\)-fixed extension needs rank \(2^r+r-1\) by the [sharp elementary-abelian block construction](fermat_absolute_shtuka_dyadic_depth_rank_20261210.md); its rational complement, faithful on \(\Phi\), needs dimension at least \(\sum_{i\in I}2^{e_i-1}\). If I is empty the elementary bound already attains it.

Use that optimal elementary abelian block extension \(E_0\) on \(G/\Phi\). Explicitly, order the generator axes and put each nonzero character \(\chi\) in block \(B_j\) according to its first nonzero coordinate j. Use independent integral coordinates \(v_j,x_\chi\), with augmentation
\[
      \alpha=2\sum_j v_j+\sum_\chi x_\chi .
\]
The action is by signs on the \(x_\chi\), and modulo 2 the change in \(v_j\) under generator \(g_i\) is \(\sum_{\chi\in B_j}x_\chi\chi(g_i)\). In particular the change in the jth coordinate under \(g_j\) is the entire jth block sum. If every generator fixes all coordinates mod 2 these sums vanish, ruling out augmentation 1. Denote by \(U_j\) the coordinate vector on \(v_j\), \(X_\chi\) the coordinate vector on \(x_\chi\).

For \(i\in I\) take the detector \(W_i=\mathbb Z_2[\zeta_{2^{e_i}}]\), with only \(g_i\) acting nontrivially there, by multiplication. In \(W_i/2W_i=\mathbb F_2[u]/(u^{2^{e_i-1}})\) the highest nonzero power of u gives an invariant residue; choose a lift \(w_i\). Write \(W=\bigoplus_{i\in I}W_i\), and \(w=\sum_{i\in I} w_i\). Choose \(A=U_j-2X_{\chi_0}\), with arbitrary \(\chi_0\) and an axis j; this has augmentation zero and nonzero invariant residue mod 2. If \(I=\{i_0\}\), choose \(j\ne i_0\), possible because \(r\ge2\). Define
\[
                 E=(E_0\oplus W)+
                         \mathbb Z_2 \tfrac{(A,w)}2 .
\]
The single half-vector is stable because both its coordinate residues are invariant. Augmentation is integral, and the inflation \(E_0\) still supplies all proper-subgroup frames.

Let \(z_i=g_i^{2^{e_i-1}}\) be the order-two generators of the socle of \(\Phi\). A nontrivial combination of these acts on the half-vector by a difference \((0,-\sum_{i\in S}w_i)\), nonzero modulo \(2E\): in the unglued coordinates the only extra relation mod 2 is \((A,w)\), whose positive component is nonzero. Therefore the socle, hence all \(\Phi\), is detected faithfully. Moreover any vector fixed by all the \(z_i\) mod 2 must be represented in the unglued lattice.

Now suppose an unglued vector \((x,y)\) were fixed mod 2 by every generator and had augmentation one. Under a generator \(g_i\) its positive and negative differences in \(E_0/2\oplus W/2\) must be \(\lambda_i(A,w)\) for a bit \(\lambda_i\). If \(|I|\ge2\), for every i there is a detector summand \(W_l\) with \(l\ne i\), on which \(g_i\) acts identically. Because \(w_l\ne0\), this forces \(\lambda_i=0\). Then x would already be a forbidden frame in \(E_0/2\). If \(I=\{i_0\}\), the same argument forces \(\lambda_i=0\) for \(i\ne i_0\), and the \(v_{i_0}\) coordinate of A is zero by the choice of j. In both cases each generator's diagonal block sum vanishes, so augmentation is zero. This proves the simultaneous upper bound with one bit.

## Why zero gluing bits cannot attain the same rank

At rational optimality there are exactly \(|I|\) faithful cyclotomic character orbits in the complementary sector, with individual degrees at least the corresponding sorted degrees \(2^{e_i-1}\); another orbit would raise the total dimension. On the socle of \(\Phi\), their signs are \(|I|\) independent linear functionals, since the action is faithful. Hence there exists one socle element evaluating to −1 on **every** complementary orbit and +1 on the fixed sector. If E split integrally as its intersections with those two rational sectors, that element would act trivially mod 2 (both signs reduce to one), contradicting the detection requirement. Thus at least one bit of gluing across the sectors is necessary, and the construction attains this sharp minimum.

The extra rank on a single cyclic branch is not incurred on a wider abelian board: another generator's block supplies the transverse marked coordinate without adding dimension. This is a finite Artin result about integral frames and detector ranks, not a claim of absolute-shtuka existence.
