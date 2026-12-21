# The two-marker Hamilton seam needs only a doubled star

**PROVED for linear recovery of the marked count register.** Start from [Lovelace's two-board mutual-edge flip](https://github.com/eliottcassidy2000/abstract-structures/blob/8cce1068f191bc135682239e0536082493b22986/concepts/rooted-size-change/chan-pak-two-marker-seam-recovers-oriented-cut-register.md). Keep its entire one-vertex polynomial, but instead of measuring both ordered differences on every pair, measure **one** orientation on every pair and the reverse orientation only along a star. This recovers the same labeled oriented register with exactly binom(n,2)+n−1 signed differences for n≥3. Each difference is still a pair of actual tournament readings. The count is optimal in the free *linear register model* below, not an information-theoretic claim about the finite set of actual tournaments.

## The quotient diagonalization

From the one-vertex data retain H, the symmetric matrix S_ij=P_ij+P_ji and the linear coefficients ℓ_i. Set z_ij=P_ij−P_ji, D_i=Σ_j z_ij and U_i=e_i+s_i. In particular ΣU=2H and ΣD=0. Subtract the known symmetric contribution from the peer's signed difference:
```
Y_ij = Δ_ij − (2H+ΣP) + (Σ_a S_ia+Σ_a S_ja)/2
     = −U_i−U_j + Z_ij,
Z_ij = z_ij − (D_i−D_j)/2.
```
This separates the symmetric nuisance U_i+U_j from the skew named seam Z. The map from z to Z is invertible over the rationals: Σ_j Z_ij=(1−n/2)D_i. Recover D from these sums, then z; combining S and z gives P. Finally ℓ_i−row_i(P)=e_i−s_i, so U supplies the endpoint vectors.

On a doubled edge {i,j}, the sum of opposite measurements gives b_ij=−(Y_ij+Y_ji)/2=U_i+U_j. Use only the n−1 edges incident with vertex 0. Then
```
U_0 = (Σ_{j≠0} b_0j − 2H)/(n−2),   U_j=b_0j−U_0.
```
With U known, one orientation of each edge recovers Z there; skew symmetry supplies the reverse, and the reconstruction closes. Differences are integer on physical input even though fractional intermediate coordinates appear.

## Which other doubled edge sets work?

When using at least one orientation on every pair, let G consist of the doubled edges. The remaining obstruction is exactly a vector u with Σu=0 and u_i+u_j=0 on G: one adjusts the independent skew entries to absorb u_i+u_j on each singly read edge. Each connected component containing an odd cycle kills its parameter. Each bipartite component (including an isolated vertex) contributes one alternating parameter; its coefficient in Σu is its bipartition imbalance. Thus the doubled set works precisely when there are no bipartite components, or one bipartite component of unequal side sizes. A balanced spanning tree does not suffice; an unbalanced tree does. An edge never read in either direction leaves its corresponding Z_ij unrestricted even if U is known.

Dimension gives a matching lower bound for this linear system: after one-vertex readings, the free variables are binom(n,2) skew entries plus n−1 parameters of U. The original endpoint identities add no constraint on these variables (Σ_i(ℓ_i−row_i(P))=0 already follows from the one-vertex polynomial). Each signed difference supplies one linear observation. This proves optimality for unrestricted real registers obeying the stated linear identities, without assuming such registers are realizable by tournaments. At n=6 it reduces 30 differences to 20 while preserving the same register that separated all finite collisions in the source note.

## Tower boundary

The operation reduces the number of physical seam experiments, not the size of the tournament or the count growth. It is a linear observability result that can be combined with [all-modulus steering in a restricted physical tower](https://github.com/eliottcassidy2000/math/blob/0bfc6e1901c6428ae4ad631a5d9719ceecc3ba22/research/lagrange-chan-pak-marked-tower-all-moduli.md), but neither result supplies a height-controlled exact target. The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is exact attainment of all positive odd targets except 7 and 21.
