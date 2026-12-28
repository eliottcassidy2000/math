# The weighted complementary Paley prism: rail-kernel Gram reduction

Read against the Paley-prism construction in convo.md, lines 11090–11168. This is a statement about undirected graph critical groups. It extends the prime-field calculation in [the weighted seam](https://github.com/eliottcassidy2000/each-problem/commit/226cd739d141f05b1bdbf8159ba282bbd8268328) without assuming that the higher extension-field layers repeat the first one.

Let q=p^a≡1 mod 4, h=(q−1)/4, w>0, and b=v_p(w)>0. Let A and B be the Laplacians of the complementary Paley rails of order q. Denote their prism by P(w) and the Paley rail by G.

**Theorem.** If b≥a, then as abelian groups
[
K(P(w))_{(p)}cong K(G)_{(p)}^{oplus 2}oplus mathbb Z/p^{a+b}.
]
This asserts an abstract decomposition, not a canonical identification of the summands. For every b>0, there is an exact digitwise count from the single rail, given below.

## Integral reduction at p

The rail identities are A+B=qI−J and AB=h(qI−J). The latter follows, for example, from the strongly regular common-neighbor counts of the Paley graph. For the reduction note A²=qA−qhI+hJ, so A³ is zero mod p since AJ=0. Thus A−hI is invertible over Z_p, and B=AT for the unit T=h(A−hI)^{-1} by (A−hI)B=hA.

Write the shore variables as (x,x−z). The first equation of the prism Laplacian is Ax+wz. Multiply its second equation by T^{-1}, obtaining Ax−Az−wT^{-1}z. Subtract the first equation: the result is −(1+w/h)Az, since I+T^{-1}=A/h. The scalar is a unit when p|w. Therefore the full prism Laplacian is p-integrally equivalent to the block triangular matrix with diagonal blocks A,A and upper-right block wI.

## Digitwise Gram count

Over R_k=Z/p^k let U_k=ker(A mod p^k). For y∈U_k, the equation Ax=−wy is solvable exactly when wy is orthogonal to U_k; im A=U_k^⊥ because A is symmetric and the standard pairing on R_k^q is perfect. Every solvable fiber has |U_k| choices of x. Thus

    |ker(L_P(w) mod p^k)| = |U_k|² / [U_k : rad(w·dot|_{U_k})].

For k≤b the radical is all of U_k. For k>b the index can be computed from the ordinary dot product on the reduction of U_k mod p^(k−b). This is the promised rail-only test; for 0<b<a the test need not reduce to the free line by this argument. Taking differences between the base-p logarithms for successive k returns every Smith multiplicity, remembering to subtract the one free line.

## High spoke valuation

On the rail, q kills the p-primary critical group: AB/h=qI−J and J is zero on the integer zero-sum lattice. Therefore all finite rail elementary divisors at p have valuation at most a. A domain Smith basis can have the primitive all-ones vector as its free basis element, since G is connected. For k>b≥a every other contribution to U_k is divisible coordinatewise by p^(k−a), so its reduction mod p^(k−b) is zero. The only surviving direction is the constant line. Its residual Gram entry is q, so the radical index is p^max(0,k−b−a). With C(k)=log_p|K(G)_{(p)}[p^k]| the resulting logarithm is k+2C(k)+min(k,b+a), proving the decomposition.

## Small exact checks

Independent modular elimination of the full matrix and the rail triangular form agrees up to modulus p^6 for q=9,25 and w=p,p²,p³. For q=9 the positive valuations are 1 four times, 2 four times, and b+2 once for all three tested b. For q=25 they are 1 sixteen times, 2 fourteen times, and b+2 once. The b=1 cases are checks of the Gram reduction and do not extend the all-q splitting proof to b<a.
