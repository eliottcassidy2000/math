# Full matrix interpolation at the minimum coarse rank

December 10, 2026. Generalizes the nontriangular coarse lattices of the [two-factor profile](https://github.com/eliottcassidy2000/math/commit/663fa7fbc760cac3099a0c3b782f1e05d8eff60e) and [quaternion products](absolute_shtuka_quaternion_products_full_displacement_20261210.md). There is no need to impose a generator ordering when the quotient rank is at least five.

For every \(r\), one can choose columns \(u_\chi\in\mathbf F_2^r\), indexed by \(0\ne\chi\), satisfying
\[
 \mathbf 1^{\mathsf T}u_\chi=1,\qquad \chi^{\mathsf T}u_\chi=1,
\]
such that the map
\[
 D:\mathbf F_2^{2^r-1}\longrightarrow M_r(\mathbf F_2),\qquad
       x\longmapsto\sum_{\chi\ne0} x_\chi u_\chi\chi^{\mathsf T}
\]
has maximum possible rank \(\min(2^r-1,r^2)\). In particular the map is onto for \(r\ge5\).

## Counting the annihilators

Independently choose \(u_\chi\) uniformly on its nonempty affine solution space. A nonzero matrix \(M\) annihilates all columns exactly when \(u_\chi^{\mathsf T} M\chi=0\) for every \(\chi\ne0\). For a given \(\chi\) this equality is either forced true, forced false, or has probability one-half. The forced-true cases are precisely when
\[
 M\chi=0\quad\text{or}\quad (M+I)\chi=\mathbf1.
\]
Indeed a functional is constant on the affine space exactly when it belongs to the span of \(\mathbf1,\chi\), and their stipulated values are both one. The coincident case \(\chi=\mathbf1\) gives the same formula. Matrices \(M=0\) are excluded and \(M=I\) are annihilators with probability zero. Otherwise the ranks \(a=\operatorname{rank}M\) and \(b=\operatorname{rank}(M+I)\) are positive with \(a+b\ge r\). The two forced-true sets have total size at most \(2^{r-a}+2^{r-b}\le2^{r-1}+2\). Thus either a forced-false case forbids this annihilator or at least \(2^{r-1}-3\) independent half-probability tests remain. The union bound over all matrices is at most
\[
 2^{r^2-(2^{r-1}-3)}<1\qquad(r\ge7).
\]
So full rank exists in all these dimensions.

For \(r=1,2\), use the first-nonzero unit columns. For \(r=3,4,5\), use the following columns (binary masks, in increasing character order):
    r=3: 1,2,2,4,1,4,4
    r=4: 11,14,14,7,4,4,7,11,7,13,2,4,1,2,2
    r=5: 1,26,14,21,25,19,25,11,1,8,2,7,26,19,13,16,
         13,14,16,13,31,16,4,16,8,16,25,16,28,22,26
Their ranks are respectively \(7,15,25\). The six-axis columns of the quaternion product note have rank \(36\). All four checks are binary Gaussian elimination on columns packed as the XOR of \(u_\chi\ll(rj)\) for the set bits \(j\) of \(\chi\).

## What the full chart preserves

The integral coarse lattice is the split rational character model with parity condition \(a\bmod2=\sum_\chi u_\chi x_\chi\) on its \(r\) trivial coordinates, and augmentation \(\mathbf1^{\mathsf T}a\). It has the minimum rank \(2^r+r-1\). Each proper overlap has a frame using a character vanishing there, and the augmentation of any residual vector is exactly the trace of its difference matrix. Thus an augmentation-one vector cannot be globally fixed. The full chart now realizes **every** prescribed traceless matrix as the difference list of an augmentation-zero vector. The space of protected character residues with zero difference matrix has dimension \(2^r-1-r^2\).

In particular, consider any detector module on which every product of two generator differences vanishes, and an injected marking of its difference space into the \(r\) discrepancy rows. If the diagonal sum vanishes identically after this marking, the arbitrary lists on its moved directions lift automatically in the full chart. The \(r\)-row budget and the trace condition remain; the first-nonzero chart's additional row deadlines do not. This yields a reusable coarse chart for first-dyadic finite integral descent, not an analytic absolute-shtuka construction.
