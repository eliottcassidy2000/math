# Cycle inner product communication and rook-grid prime resonance (directory 146)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000146-inner-product-depth-two-threshold/README.md) motivates inner product as a finite rank-sensitive observable. We study ordinary cycle space inner products over F_p and deterministic symbol communication, not threshold-circuit lower bounds or their proof.

For a connected graph G, orient its edges arbitrarily and let B be its incidence map over F_p. Let Z=ker B (cycle space), dim Z=m−n+1. Restrict the edgewise bilinear dot product to Z; its radical is Z∩im B^T, the bicycle space. Write β_p=dim(Z∩im B^T). Because L=BB^T is the graph Laplacian, the map B^T carries ker L onto the bicycle space with kernel the constants. Therefore
                  β_p=nullity(L mod p)−1,
         rank of cycle inner product r=m−n+1−β_p.

## Exact communication criterion

Suppose Alice and Bob hold arbitrary x,y∈Z and want x·y∈F_p. Communication uses single symbols in F_p, no shared randomness. At nonzero pairing rank r, the deterministic worst-case cost is exactly r symbols when only Bob must output, or r+1 when both must output. At r=0 the answer is constant zero.

Proof: quotient by the radical and choose an appropriate dual coordinate basis so that the pairing is ordinary dot product on F_p^r. Alice sends r coordinates; Bob computes and optionally returns one symbol.

For a lower bound when Bob alone must output, consider the complex answer character matrix C_(u,v)=exp(2πi(u·v)/p) on F_p^r. Its p^r rows are mutually orthogonal, rank p^r. Each transcript rectangle contributes rank at most one, because Bob's answer in it is a function of his local input and the transcript; thus a depth-d p-ary protocol has at least p^r leaves and d≥r. This applies to arbitrary interactive protocols.

If both must output, each leaf rectangle A×D is monochromatic in the F_p-valued dot product (both local answer functions must coincide on every combination). For fixed a₀∈A,d₀∈D let U,V span the differences from these anchors. Then U⊥V and |A||D|≤p^(dim U+dim V)≤p^r. Equality forces A=a₀+U,D=d₀+V,V=U⊥; monochromaticity also forces a₀∈V⊥=U,d₀∈U⊥=V, so the only color of an equality-size rectangle is zero. Since some input pairs have nonzero dot product, at least one rectangle is strictly smaller. Covering p^(2r) ordered pairs therefore needs strictly more than p^r leaves and depth at least r+1. This proves the stated exact interactive costs. For the original degenerate pairing we restrict to any nondegenerate quotient representatives to obtain the same lower bound.

## Complete graph and complete bipartite graph

For the complete graph K_n, L=nI−J over F_p, so β_p=0 unless p|n, in which case β_p=n−2. In particular the binary cycle pairing at K5 has rank six and at K4 rank one; the odd/even transition affects the pairing even though cycle-space dimensions grow smoothly.

For K_{a,b}, L has diagonal blocks bI_a,aI_b and cross blocks −J. Solving the row-constant equations gives:
- p divides neither a nor b: β_p=0.
- p divides a only: β_p=b−1.
- p divides b only: β_p=a−1.
- p divides both: β_p=a+b−3.
Thus the binary cycle-pairing rank for odd-odd shores is (a−1)(b−1); K3,3 gives four. For an even a and odd b it is (a−2)(b−1), for odd a even b the transpose; both even gives (a−2)(b−2).

## Rook grid (Cartesian product K_a □ K_b)

Let a,b≥2. The ab matrix cells form a rook graph with edge count m=ab(a+b−2)/2, so the cycle space dimension is m−ab+1. Its Laplacian is the Kronecker sum
        (aI−J_a)⊗I_b + I_a⊗(bI−J_b).
The following is the exact all-prime bicycle dimension:
```
condition                              β_p
p | (a+b)                           (a−1)(b−1)
p | a, p ∤ b                         a−2
p | b, p ∤ a                         b−2
p ∤ a b (a+b)                         0
```
Proof. If p divides neither size, each factor splits constants (eigenvalue zero) and even-sum or zero-sum complement (eigenvalue a or b); on tensor blocks eigenvalues add. The only extra kernel occurs when a+b=0 in the field and has dimension (a−1)(b−1). If just a is divisible, its Laplacian is −J_a of rank one with square zero; over the b-constant subspace its kernel has dimension a−1, and adding the nonzero scalar b on the other tensor block makes the nilpotent invertible after shifting. Subtract one for the bicycle dimension. The other case is symmetric. If both sizes are divisible, each J matrix decomposes into a single size-two nilpotent Jordan block and the remaining size-one zero blocks. Their Kronecker sum has kernel dimension two on the 2×2 block (direct four-vector calculation in every characteristic), one per mixed 2×1 block, and one per 1×1 block. Hence nullity 2+(a−2)+(b−2)+(a−2)(b−2)=ab−a−b+2; subtract one to obtain (a−1)(b−1).

At p=2, the 2×2 grid is C4, whose one-dimensional cycle is entirely radical (zero communication); 3×3 has cycle dimension ten, radical four, pairing rank six (exactly six or seven bits depending on output ownership). At 4×4 cycle dimension 33, radical nine, rank 24. At a=b=5, p=2 gives dimension 76, radical16, rank60, while p=3 gives radical0 and rank76. Thus a fixed geometry can exhibit exact prime-dependent resonance of its communication budget.

Independent check of the grid theorem: direct modular Gaussian elimination of the ab×ab Laplacian on every a,b=2,...,7 and p=2,3,5,7, 144 cases, matched the table. The Jordan argument proves arbitrary sizes and primes. The number β_p is also the p-rank of the graph's finite critical group, from the integral reduced Laplacian presentation.

## Archive joins

- [Disjoint-pair tournament rank pairing](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/hardy-tournament-disjoint-pair-four-class-rank-pairing.md): odd-size cut/cycle split is the K_n p=2 first entry. Here the exact resource is communication on the retained cycle quotient, and the matrix grid produces new prime-dependent pairings.
- [Weighted nonagon critical group](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/weighted-nonagon-critical-group-away-from-three.md): rook edges and switches govern local Laplacian torsion. A pure rook graph's all-prime p-rank has the closed residue table above; this is not a computation of that larger nonagon.
- [Chan–Pak ordered communication Kraft registers](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/euler-chan-pak-ordered-communication-kraft-registers.md): output ownership changes the exact communication cost even for a one-bit statistic. The monochromatic-rectangle bound here explains the +1 symbol in a different bilinear carrier.
- Peer [tournament seam mod-four communication](https://github.com/eliottcassidy2000/math/blob/1a6cd1f6744575bb2dc0ff298e9a17928cc3f1cd/research/hadamard-tournament-seam-mod4-communication.md): independent cyclic triangle gadgets encode inner products. In the current graph-constrained model the bicycle radical identifies exactly how many inner-product coordinates survive; no equality with the Hamilton-path count is assumed.

Pure finite graph algebra and a deterministic protocol lower bound, not a general depth-two threshold lower bound or PH result.
