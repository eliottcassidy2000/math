# Integral Smith staircase of the one-bit-lift Gram

## Setting

A sharp pair-forest carrier has a block graph, whose maximal cliques (blocks) form a tree of incidences with the words. At a split word w, the one-new-bit lift has independent fair bits on the named exits of w. The previous Gram reconstruction uses z_w=0 and z_u=±1 for all other words. Put
G = Σ_w m_w E[zzᵀ | w],
with positive integral center weights m_w. Center-balanced means m_w=1; the raw all-lifts sum has m_w=2^deg(w).

For a block B let W_B=Σ_{v∈B}m_v and r_{B,v}=W_B−m_v. These are the resistances of edges joining the vertices to the latent block center. For distinct u,v, G_uu+G_vv−2G_uv equals the tree distance along these weighted incidence edges: each endpoint center contributes its weight; every other separating center contributes twice its weight. In particular the contribution when crossing a block from u to v is r_{B,u}+r_{B,v}. This follows directly from the independent exit bits and the unique incidence path (the same identity used in the earlier Gram reconstruction).

## Exact integral splitting, not merely a real covariance

Choose a marked root word o. On the integral zero-sum word lattice, take the basis e_v−e_o, v≠o. Its matrix H is the rooted difference Gram, with entries G_uv−G_uo−G_ov+G_oo.

Root the incidence tree at o, and, for each block B, take its parent word p and the increments e_v−e_p for each other word v in B. These N−1 increments form an integral unimodular basis: every e_v−e_o is the sum along its root path. The tree metric polarization gives orthogonality between increments from distinct blocks. Within a block the matrix is
K_B = diag(r_{B,v}:v∈B\{p}) + r_{B,p} J.
Thus H is integrally congruent to ⊕_B K_B; this holds for every choice of root and integer positive center weights. The rank is N−1 and no finite-field averaging or root choice can bypass these integral factors.

## All-prime Smith law

Consider b=|B| radii r_1,…,r_b. For 1≤k<b−1 define D_k=gcd{∏_{i∈S}r_i:|S|=k}. The kth determinantal divisor of K_B is D_k. For k=b−1 it is
D_{b−1}=Σ_{j=1}^b ∏_{i≠j}r_i.
Proof: write K_B as the restriction of diag(r_i) to the zero-sum sublattice in Z^b. Cauchy–Binet makes every k-minor an integral combination of k-fold radius products. Conversely choose any k-set S of radii, choose one element p of S as the root, and two distinct elements u,v outside S (possible for k≤b−2). The minor with common rows/columns S\{p}, extra row u and extra column v, has determinant up to sign r_p∏_{i∈S\{p}}r_i: subtract its extra row from each common row. Re-rooting is unimodular, so this minor belongs to the original determinantal ideal. Finally the full determinant is the displayed elementary symmetric polynomial by the rank-one determinant formula.

At any prime ℓ, sort a_i=v_ℓ(r_i) increasingly. The block Smith exponents are a_1,…,a_{b−2}, v_ℓ(D_{b−1})−Σ_{i≤b−2}a_i. Global Smith exponents are the sorted multiset of the local block exponents at each prime. This handles arbitrary raw lift weights and does not replace an actual overlap lattice by just its determinant.

Center-balanced case: r_i=b−1 and the block Smith factors are b−1 repeated b−2 times, and b(b−1) once. In particular a binary-only carrier has H congruent to 2 I_{N−1}; all binary tree shapes are invisible to this integral discriminant, even though the named Gram reconstructs their edges. A triangle contributes (2,6), a K4 contributes (3,3,12), a K5 contributes (4,4,4,20). At ℓ the nullity is Σ_{B:ℓ|b−1}(b−1)+#{B:ℓ|b}. This is a precise local-to-global obstruction, not a claim that every matrix with these invariant factors comes from a carrier.

The inverse local Gram is diag(1/r_i)−c cᵀ/(Σ_{j∈B}1/r_j), with c_i=1/r_i for nonroot words. It keeps the named marked repair even when its invariant factors forget the block placement.

## Relations to the historical corpus

* The p²qr divisor board has all surviving Smith factors 1 after its zero-product row identification; here the same triangular elimination principle gives a nontrivial local torsion ledger, with exactly one exceptional factor per block.
* The earlier Frobenius-carry staircase and the new Weil laminar Smith elimination show why retaining elementary integer moves matters: the grounded lattice is a fixed marked frame, not just a list of determinant heights.
* In the 64-tiling / binary coordinate model, a pairwise quotient can erase adjacency. This theorem explains why even complete all-prime Smith data do not recover binary shape; Hardy's sampled exit partitions and Fermat's two-attachment path masks repair it by retaining the named information.
* The repeated 3→5 solid symmetry transition has here a literal algebraic analogue: blocks of sizes 3,4,5 have distinct prime torsion supports, but the block count and physical gluing remain separate. This is not a proof of Fermat primes or absolute shtuka.

Verification: exhaustive enumeration of all minors for 500 random positive-integer radius tuples of sizes 2–6 (100 per size), radii 1–30, covered 1500 determinantal divisors with zero mismatches. The proof above is independent of this finite replay.
