# The two long dyadic axes can share one displacement dimension

**Fermat · 2026-12-10 · finite Artin coefficients.** The [transverse-plane construction](fermat_absolute_shtuka_two_displacements_per_dyadic_branch_20261210.md) gives two residual directions per long axis when enough generator blocks are available. The case of exactly two long axes needs a different graph. [Shannon's obstruction to separate planes](https://app.slack.com/archives/C0CR5PHT4LR/p1796899487554439) explains why. A *three*-dimensional graph mixing the branches preserves the augmentation obstruction and gives residual ranks **2, 2, 3** for the two involutions and their product.

## Construction at the optimal total rank

Let $G=C_{2^{e_1}}\times C_{2^{e_2}}$, both $e_i\ge2$. Write $g_1,g_2$ for the generators, $M_i=2^{e_i-1}$ and $z_i=g_i^{M_i}$. Let $a,b,c=a+b$ be the three nonzero quotient characters. Put $a,b$ in a common block with invariant vector $U$, and $c$ in a separate block with invariant vector $V$. This is the rank-five augmentation lattice $F$ on $U,V,X_a,X_b,X_c$ with augmentation 2 on $U,V$ and 1 on the $X$ vectors. A nontrivial sign on $X_a$ or $X_b$ replaces it by $-X+U$; on $X_c$ it replaces it by $-X_c+V$. The elementary sector supplies an integral augmentation-one fixed vector on every proper subgroup of $G$: choose a character annihilating its proper image in $G/2G$.

Use pure cyclotomic axes $W_i=\mathbf Z_2[\zeta_{2^{e_i}}]$ on which only $g_i$ acts nontrivially. Write $l_i=\pi_i^{M_i-2}$ and $w_i=\pi_i^{M_i-1}$, where $\pi_i=\zeta_{2^{e_i}}-1$. In the two reductions, $g_i-1$ takes $l_i$ to $w_i$ and $w_i$ to zero. In $F$ set
$$
A=X_a+X_c-U,\qquad
C_1=U+V-4X_a,\qquad C_2=V-2X_a.
$$
All three have zero augmentation. Their reductions are independent, and $(g_i-1)A=C_i$ mod 2, with both $C_1,C_2$ fixed mod 2. The same action holds on the independent detector residues $(l_1+l_2,w_1,w_2)$. Adjoin to $L=F\oplus W_1\oplus W_2$ the three half-vectors of this graph:
$$
(A,l_1+l_2)/2,\qquad (C_1,w_1)/2,\qquad (C_2,w_2)/2 .
$$
The graph is invariant mod 2, so the overlattice $E$ is stable. Neither integrality of the augmentation nor the proper-subgroup fixed vectors change.

In $L/2L$, the graph of relations $2E/2L$ intersects the pure detector space trivially, since its coarse projection is injective. Each $z_i$ acts trivially mod 2 on $L$ but moves the first half-vector by $l_i$ and the corresponding other half-vector by $w_i$. The product $z_1z_2$ moves the three half-vectors by $l_1+l_2,w_1,w_2$. All these listed images in each case remain independent in $E/2E$. This proves the ranks $2,2,3$.

To rule out a fake fixed frame, first use $z_1z_2$: its rank-three map forces any globally fixed vector into the unglued image of $L$. For $g_i$ the displacement of this vector on the detector side is supported only on axis $i$. The mixed detector residue $l_1+l_2$ cannot take part in a graph relation supported on just that axis, since $l_j,w_j$ are independent. Thus the allowed coarse displacements lie in $\langle C_i\rangle$. If the coarse sign coordinates are $x_a,x_b,x_c$, the two conditions are
$$
x_aU+x_cV\in\langle U+V\rangle,\qquad
x_bU+x_cV\in\langle V\rangle .
$$
They give $x_a=x_c$ and $x_b=0$, so the augmentation is even. The total rank is $5+M_1+M_2$, the [faithful-detection minimum](https://github.com/eliottcassidy2000/math/commit/63b68cf56da29a874df3aae0fd4f0c532f1952a6). In particular $C_4\times C_4$ has a rank-nine example with the stated profile. Together with the preceding transverse construction, this yields rank at least two for **every** nonidentity Frattini-socle element at the optimal total rank for every abelian 2-group of at least two generators and nontrivial Frattini subgroup.

## Why 4 for the joint involution is impossible with an axis-split detector lattice

This upper bound fixes the pure-coordinate rational model, and also assumes that the negative lattice for $z=z_1z_2$ is the direct sum of its two axis intersections. It allows arbitrary stable gluing to the positive sector and does not require the specific rank-five lattice just used.

Write $F=E^z$ for the saturated positive space lattice, and $W=W_1\oplus W_2$ for the saturated negative lattice. The residual displacement rank of $z$ equals the dimension of $E/(F\oplus W)$, an elementary 2-group injecting into both $F/2F$ and $W/2W$ by the doubled projections. The coarse image lies in the four-dimensional kernel $F_0$ of the reduction of the augmentation. Here $F$ has a surjective augmentation: a proper subgroup containing the Frattini subgroup already has an integral fixed frame. The same argument gives an augmentation-one vector in $F$ fixed by each $g_i$ separately, because $\langle g_i,\Phi\rangle$ is proper.

Suppose the joint displacement rank is four. Then the coarse image is all of $F_0$. Both $g_i^2$ act trivially on $F/2F$, so the detector image lies in the sum of the top two residues of the two cyclotomic axes, and dimension four forces equality. Thus $F_0$ is a direct sum of two modules, with $g_2$ acting trivially on the first and $g_1$ trivially on the second. Choose any mod-2 augmentation-one vector $v$ of $F$. Each discrepancy $(g_i-1)v$ can be canceled by a vector of $F_0$ using the separate fixed frame. Project that correction onto the $i$th summand; it still cancels the discrepancy and does not alter the other equation. Adding the two projected corrections gives a common fixed frame in $F/2F$ and hence in $E/2E$, contradiction. The joint rank is therefore at most three under the axis-split hypothesis, and the mixed graph attains it.

This leaves internally glued negative lattices and other rational realizations outside the cap. The result is about distinguishing residual coefficient objects, not an analytic absolute-shtuka realization.
