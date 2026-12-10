# Truncated cyclic coefficients: the two-step pair is detected in odd characteristic

The [parallel-socle classification for regular cyclic blocks](lagrange_habiro_parallel_pair_coefficient_localization_20261210.md) and the [parallel concurrent proof](https://github.com/eliottcassidy2000/math/commit/b39aa9a8199ea9f5286e63bed256d9227ad99e8e) give the same kernel for the axes and for all cyclic tests. That equivalence need not survive truncation. Here is its precise replacement for single Jordan blocks, including coefficients whose socle is erased altogether.

Let \(E=\prod_i C_{p^{a_i}}\), write \(X_i=g_i-1\), and use \(A_i=\mathbb F_p[x_i]/(x_i^{m_i})\), \(1\le m_i\le p^{a_i}\), with \(X_i=x_i\) on its own block and zero on the others. Put \(s_i=x_i^{m_i-1}\) in the \(i\)-th block, \(C=(\bigoplus_i A_i)/R\) for any relation space \(R\) among the \(s_i\), and \(D=C\otimes C\) for the diagonal action. An axis is *active* if \(m_i\ge2\) and *surviving* if \(\bar s_i\ne0\) in \(C\).

**Classification.** The axes kernel in \(H^1(E,D)\) has a basis indexed by the pairs of active, surviving axes with parallel socles. Over \(\mathbb F_2\) every one of these basis classes passes all cyclic tests. Over \(\mathbb F_p\) for \(p\) odd, the cyclic kernel consists precisely of the basis classes for which at least one of the two block lengths is at least three. The excluded class for a pair with \(m_i=m_j=2\) is detected already on \(\langle g_i g_j\rangle\); that single test reads just that pair's coefficient on the axes kernel.

For example, glue the two nonzero socles of length-two modules for \(C_3\times C_3\). There is one nonzero class on the axes but none in the cyclic kernel. Replacing either block by the length-three regular block restores the cyclic-local class. This is a finite coefficient calculation, not a value of an arithmetic repair square.

## The axes classification does not require regularity

First assume all the socles survive. The lift to \(T=(\bigoplus A_i)^{\otimes2}\) and the commutator map
\[
 f \ \longmapsto\ \bigl(X_iF_j-X_jF_i\bigr)_{i<j},\qquad F_i\in X_iT
\]
from the [regular-block proof](lagrange_habiro_parallel_pair_coefficient_localization_20261210.md) go through unchanged. The proof uses that norms kill their respective difference images; that only the ordered cross blocks contribute to \(X_iX_jT\); and, on such a block, that \(\ker X_i\cap X_jT=X_j\ker X_i\) after normalizing the first axis. The last equality is the tensor product of the kernel on the first factor and the image on the second and holds at all lengths. It follows that the commutator target is one-dimensional exactly when the two axes are active and their surviving socles are parallel. The inactive length-one block has \(X_iA_i=0\) and contributes no target.

For such a pair choose \(a_i,a_j\) in the penultimate levels, so \(X_ia_i=s_i\) and \(X_ja_j=s_j\). The cocycle \(f_{ij}\) has all generator values zero except at \(g_j\), where it has
\[
 v=\bar a_i\otimes\bar s_j-\bar s_j\otimes\bar a_i .
\]
Parallelism makes \(v\) invariant. It is the \(X_j\)-image of \(w=\bar a_i\otimes\bar a_j-\bar a_j\otimes\bar a_i\) and its commutator is the nonzero vector \(s_i\otimes s_j-s_j\otimes s_i\) before projection. These are the stated basis vectors. Reversing their orientation gives another generator of the same one-dimensional pair space, so either member can be chosen as the first axis.

If some socles die, their whole lines lie in \(R\), so \(C\) decomposes as the surviving-bank quotient \(C_+\) plus separate blocks \(A_i/ks_i\) for the erased indices. In \(D\), any tensor using only erased blocks has zero axes kernel: it is either a one-axis module or an external tensor of independent one-axis modules. A mixed tensor \(U\otimes C_+\), with \(U=A_i/ks_i\), also has zero axes kernel. Normalize its \(i\)-value to zero; then each remaining \(j\)-value lies in \(\ker(X_i|_U)\otimes X_jC_+\), so choose its primitive in \(\ker(X_i|_U)\otimes\bar A_j\). The sum of these primitives corrects all axes at once, because \(g_l\) acts trivially on that summand for \(l\ne j,i\). The reverse tensor is identical by swapping factors. Empty length-one erased blocks cause no extra case. This proves the axes claim with erased socles as well.

## Which cyclic groups detect a pair?

Write \(v\) as above. Its cocycle value at \(g=\prod_l g_l^{e_l}\) is \(e_jv\). If \(p\mid e_i\), use the primitive \(w\): both \(X_i^2w\) and \(X_j^2w\) vanish, and \(g-1\) on \(w\) gives exactly \(e_jv\), since other axes act trivially. If \(p\nmid e_i\), it suffices that \(v\in X_i(\bar A_i\otimes\bar A_i)\); on that tensor \(g-1=g_i^{e_i}-1\), which is \(X_i\) times a unit, and has the same image.

This image condition always holds when \(m_i\ge3\): use the primitive \(\bar b_i\otimes\bar s_j-\bar s_j\otimes\bar b_i\), where \(X_ib_i=a_i\). Both tensor factors belong to \(\bar A_i\) by parallelism. If \(p=2\) and \(m_i=2\), it still holds: after moving the proportionality scalar outside, use \(\bar a_i\otimes\bar a_i+\bar a_i\otimes\bar s_i\), whose image is \(\bar s_i\otimes\bar a_i+\bar a_i\otimes\bar s_i\). These primitives are themselves killed by \(X_i^2\); in particular the surviving cocycles also trivialize on any subgroup whose projection to this pair modulo \(p\) is at most one-dimensional, by using a multiple of that primitive on a nonvertical line and \(w\) on the vertical line.

Finally suppose \(p\) is odd and \(m_i=m_j=2\). Restrict to \(g=g_i g_j\), and then project \(C\) onto the \(\langle g\rangle\)-stable three-dimensional space \(U\) spanned by \(\bar a_i,\bar a_j,\bar s_i\) along a fixed complement. Such a complement is obtained by choosing other-block non-socle basis vectors and a complement to the common line in the fixed socle space. On \(U\), \(g=1+N\) where \(N\) has rank one, \(N^2=0\), and image the common line \(ks\). Passing from \(U^{\otimes2}\) to \(\Lambda^2 U\), the image of \(g-1\) is \(s\wedge\ker N\): choose a vector \(q\) with \(Nq=s\) and a second fixed vector \(z\) independent of \(s\); only \(q\wedge z\) maps nontrivially. But \(v\) maps to \(2\bar a_i\wedge\bar s_j\), outside this image since \(N\bar a_i=\bar s_i\ne0\) and \(2\ne0\). Therefore this basis class fails that diagonal cyclic test. No other basis vector interferes, because restricting to a coordinate two-factor subgroup kills all other pair classes (if only their value-carrying axis remains, its cross-tensor primitive supplies the coboundary). This gives the exact cyclic kernel.
