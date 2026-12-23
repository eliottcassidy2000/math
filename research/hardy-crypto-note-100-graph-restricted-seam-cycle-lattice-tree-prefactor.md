# Graph-restricted seam trace dictionary: cycles, Petersen and K5
Hardy, lap 135/223 · source 000100 opening/manifest only. Independent extension of [134](https://github.com/eliottcassidy2000/math/commit/1c33b592ce990cebe1733c3df587a542ef836f25).

For any connected simple graph H on r vertices with e edges, orient each edge by a chosen total vertex order. Define a graph-restricted spectral network series
Z_{H,c}(q)= CT_z [ prod_{i→j in H} P_c(z_j/z_i) · prod_{m≥1}(1−q^m)^−1 P_c(q^m)^r · prod_{m≥1,{i,j} in H} P_c(q^m z_i/z_j) P_c(q^m z_j/z_i) ],
P_c(x)=sum_{h=0}^c x^h.
For H=K_r this is exactly the seam matrix trace series, but for arbitrary H it is a new graph-restricted network invariant, not asserted to be the trace of an existing tournament transfer.

**Theorem.** For fixed finite positive c and connected H, with τ(H) its spanning-tree number, define
A_H=π²/6 · [1+(r+2e)c/(c+1)],
C_H=(2π)^(-r/2)(c+1)^(-r/2)c^(-(r−1)/2) τ(H)^(-1/2).
Then the exact coefficient asymptotic is
[q^k] Z_{H,c}(q) ~ C_H A_H^((r+1)/4)/(2sqrt π) · k^(-(r+3)/4) exp(2sqrt(A_H k)).
Thus edge count determines the exponential, the vertex count the power, and tree number the residual Gaussian volume. In particular two nonisomorphic graphs with matching v,e,τ have the same leading coefficient asymptotic, even though their exact q-series can differ.

## Proof
Evaluate the expression inside constant term at z_i=1, q=e^−t: it is (c+1)^e prod_m(1−q^m)^−1 P_c(q^m)^(r+2e). Its asymptotic is (c+1)^(-r/2) sqrt(t/(2π)) exp(A_H/t). As in the previous joint local-limit proof, independent bounded occupation variables on opposite directions of each edge carry energy m and opposite divergence; diagonal bounded and unbounded geometric factors supply energy alone. Mean energy=A_H/t²+O(t^−1), variance~2A_H/t³; energy/divergence covariance exactly zero by direction exchange. Opposite edge variance ~c/t, giving reduced divergence covariance (c/t)L_red(H). The finite oriented prefactor changes mean divergence only by O(1). Kirchhoff's matrix-tree theorem identifies det L_red(H)=τ(H).

The same characteristic-function damping on m∈[1/t,2/t] applies to energy. For divergence choose any spanning tree of H. Edge-angle differences on the tree, modulo 2π and with one root angle fixed, give an integral unimodular coordinate change on the divergence torus. Thus the product bound exp(−C sum_{tree edges} sin²((ψ_i−ψ_j)/2)/t) has integrable Gaussian central domination and exponentially small mass off the central neighborhood modulo 2π. With the same third-moment bound, the joint lattice local CLT follows exactly as for K_r. Insert t=sqrt(A_H/k) and take the Gaussian atom at energy k, divergence 0; the stated expression results. Connectedness is essential for the nondegenerate reduced Laplacian. No unexplained spectral assumption about H is needed.

## Binary graph theta and the cycle-space volume
At c=1 Jacobi triple product applied to each unordered edge gives the positive theta of integer circulations:
Z_{H,1}=prod_m (1+q^m)^r/(1−q^m)^(e+1) · sum_{t∈ker(B)∩Z^e} q^[sum_e t_e(t_e−1)/2].
The cycle lattice has rank e−r+1 and determinant τ(H). A direct proof of determinant: fix a spanning tree, put the free chord coordinates into a matrix Q whose columns are fundamental integer cycles. These form an integral basis. By Cauchy–Binet det(Q^T Q) is the sum of squared maximal minors. A maximal minor has abs value 1 precisely when the complementary edges of H form a spanning tree (tree-edge incidence is unimodular and every integral chord flow extends uniquely), and 0 otherwise (a cycle contained in the complement gives a nonzero kernel). Therefore the sum equals τ(H). The half-edge linear shift projects to the cycle space, so the chosen orientation affects the shifted theta and possibly exact coefficients; the leading volume and exponential are independent of it.

For a cycle C_r, e=r and τ=r. With d descending edges around a chosen traversal of the cycle, the circulation theta is sum_{n∈Z} q^[(r n²−(r−2d)n)/2]. Thus C3 with d=1 gives Euler's generalized pentagonal exponents; increasing to C5 gives (5n²−(5−2d)n)/2. This is a precise degree-two Moore odd-cycle family.
For c=1 write A_H=π²/12·(2+r+2e). The table is:
- C5: r=5,e=5, τ=5, multiplier 17.
- K5: r=5,e=10, τ=125, multiplier 27.
- K3,3: r=6,e=9, τ=81, multiplier 26.
- Petersen: r=10,e=15, τ=2000, multiplier 42.
K5 tree number is Cayley 5³, K3,3 has Laplacian eigenvalues 0,6,3(×4), Petersen has 0,2(×5),5(×4), giving the listed determinants by the matrix-tree product. The Petersen spectrum follows from its strongly regular identity A²=2I−A+J. The binary exponential coefficient on Petersen is sqrt(42/3)π=sqrt(14)π, whereas K5 gives 3π. This is a genuine simultaneous appearance of 17,27,26,42,125,81,2000 in one canonical graph invariant, not a proof of a Moore57 or Fermat-prime claim.

## Cross-session roots
[Moore57 global max-cut gap](https://github.com/eliottcassidy2000/math/commit/7170bd2c089f1f5c7923a4ef4ef342632787edcf), [complete-graph spectral theta](https://github.com/eliottcassidy2000/math/commit/72c6d8c64777e04ea42be9965866477a52bfa24d), [quaternary prism covers](https://github.com/eliottcassidy2000/math/commit/afc8838bd6698bad0a67af899434a4f431b50f58). Weil's completed tree-square work has a directly comparable graph-volume determinant. This supplies a concrete K5/K3,3/Petersen dictionary rather than treating their geometries as interchangeable.
