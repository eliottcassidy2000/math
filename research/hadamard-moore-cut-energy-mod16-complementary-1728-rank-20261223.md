# Exact mod16 Moore cut-energy law: the complementary rank 1728 (pass 152)

Directory 000091: operational technology excluded. Independent extension of [cut-projection moments](https://github.com/eliottcassidy2000/math/commit/ab3b3529798fc2c9d392fec19c2cef727aed5a57) and Shannon's [Moore cut-size mod4 Gauss phase](https://app.slack.com/archives/C0CR5PHT4LR/p1798004257819819).

For any odd-degree Moore graph, v=d²+1, A adjacency, L=dI−A, let b be divergence of an orientation and N=(d+1)||b||²+b^T A b = v * cut projection energy. Uniform random orientations produce N≡2 mod8 always. The two mod16 residues 2 and10 have an exact binary Gauss imbalance of magnitude

    |Pr(N=2 mod16)−Pr(N=10 mod16)| = 2^(−r/2),
    r = v−rank_F2(L)−1.

For d=3,7,57, r=4,20,1728 respectively. Thus the hypothetical degree57 has a literal 1728-dimensional quadratic phase, complementary to the 1521-dimensional Laplacian rank. The sign is determined by the graph's cut-size mod4 Gauss sign via a precise product formula below.

## Integral-to-binary transport
Fix reference orientation b0 having b_i≡d mod4 except one named root o with d−2. This exists because flipping edge directions changes the indegree parity vector by the edge incidence image E={sum y=0 mod2}, and total indegree parity is odd (e=vd/2 odd). Write C=(d+1)I+A, b'=b0−2B x for arbitrary edge-flip bits x, integer incidence B. With integer y=B x (sum0),

    N'−N0 = 4(y^T C y−b0^T C y).

The bracket is always even: C diagonal even, b0^T C has all odd entries, y sum0. Baseline N0≡2 mod8 follows by substituting b0≡d*1−2e_o mod4 and using C1=(2d+1)1. For N0 mod16, same substitution differs by 8 sum z for the lift b0=d*1−2e_o+4z; the sum-zero requirement fixes sum z=−(dv−2)/4. Therefore

    N0 ≡ d²(2d+1)v−4d(2d+1)+4(d+1)−2(dv−2) mod16,

which gives d3:10; d7 and57:2.

The half-bracket q=(N'−N0)/8 mod2 descends to y mod2 in E: changing the lift by 2z of sum0 leaves it unchanged. For binary indicator z=1_S with |S| even, use sum-zero lift z−|S| e_o and write p=C b0. Expanding gives q(z)=e(S)+sum_{i∈S}(p_i−1)/2 mod2. By the chosen reference p≡d(2d+1)1−2 A e_o mod4, so constant term vanishes on E:

    q(z) = e(S) + (Az)_o mod2.

Uniform orientation flips make z uniform on E, since graph is connected.

## Rank and vanishing on radical
Over F2, A²=A+J and A³=A. On E, A and L=I+A are complementary orthogonal idempotents. Polar form of q is A on E. Its radical is ker(A|E) plus span1; hence rank = (v−1)−[(rank L−1)+1]=v−rank L−1. Indeed L²=L+J on full vertex space, rank L|E=rank L−1 (for any odd vector w, L²w=Lw+1 and Lw not in image of L|E). All other eigenvalues on E are 0 or1. rank L equals odd ordinary eigenvalue multiplicity plus one (one size-two nilpotent block at zero from J), giving 5,29,1521 as stated.

Put q_edge(z)=e(S) mod2. Neighbor columns of A have zero q_edge (triangle free), and polarized pair form of transformed columns is A³=A. Hence q_edge(Az)=q_edge(z) on all binary vectors. For z∈E, q_edge(Lz)=q_edge(z+Az)=0 because the remaining cross is z^T A² z=0 on E. Thus q vanishes on ker A|E=im L|E. Also q(1)=e+d mod2=0. Radical completely vanishes; quadratic Gauss magnitude is exactly 2^(−r/2). (Symplectic basis pairing proves the standard binary quadratic Gauss magnitude; each nondegenerate pair contributes magnitude2.)

## Sign relation to cut-size Gauss phase
On E define q_weight(z)=|S|/2 mod2, q_L=q_edge+q_weight (this equals cut size/2 mod2). Decompose E=imA direct sum imL, orthogonal for dot product. From Moore neighbor intersections, |Az| mod4 =d|z|−2[binom(|z|,2)−e(S)], giving q_weight(Az)=q_edge(z) for |z| even. Thus q_L vanishes on imA. Also q_edge vanishes on imL as proved.

Consider q_weight(z)+z_o on E. Its total Gauss sum is real part of (1−i)(1+i)^(v−1), positive since v≡2 mod8. It factors on imA as q (because Az=z there), and on imL as q_L(z)+z_o. On imL the anchor linear functional z_o is paired with w=L e_o+1 in the dot form: w∈imL, z·w=z_o. Shift multiplies its Gauss phase by (−1)^q_L(w), and w is complement of closed neighborhood, whose cut size is d(d−1), so q_L(w)=d(d−1)/2 mod2. Hence if sigma_L is the sign of the ordinary cut-size mod4 Gauss real part, then

    sign E[(-1)^q] = sigma_L * (−1)^((d−1)/2).

For Petersen independent census of 2^15 orientation divergences gives N residues 2:12288, 10:20480, as predicted by r4 and N0=10. For HS the peer negative cut-size phase gives P(N=2)= (1+2^-10)/2. For hypothetical degree57 P(N=2)= (1+sigma_L 2^-864)/2; determining sigma_L remains separate. This is an exact complementary quadratic phase, not a proof or disproof of Moore57 existence.

## Atlas roots
- [Anchor-chain hidden Smith carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-chain-smith-mixed-four-phase-tower.md): keep a marked residual phase after scalar overlap.
- [Critical complement congruence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-critical-random-complement-congruence.md): complement produces a distinct residue law.
- [Chorded Young Gauss octant](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-gauss-octant-collatz-height.md): actual Pythagorean complementary geometry.
