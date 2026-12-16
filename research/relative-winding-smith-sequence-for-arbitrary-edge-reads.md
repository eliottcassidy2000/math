# Every physical edge read has a relative winding Smith profile

This combines [Euler's deleted-edge determinant interpretation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/be154ec61b8d7e118070a80ca73607e8cb53031f/notes/winding-localization-minors-are-deleted-edge-winding-indices.md) with [Hadamard's prime-power Smith fiber distinction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6eb0a440a7520c58e3bf58c20f939ad4cf0f7448/notes/complete-clock-smith-fibers-and-prime-power-erasure-weights.md). It applies to arbitrary J and any number of winding coordinates; the matrix here reads named edge flows of winding-zero circulations, not vertex potentials.

Let G be connected, L its integral circulation lattice, W its marked winding map, Λ=W(L), and K=ker W in L. Let J be any edges being read, G'=G−J, c be its component count (including isolates), Λ'=W(L(G')), and π the restriction to the coordinates J. Contract the components of G' and retain J, including resulting loops; write ∂_J for the resulting divergence on the c vertices.

## Exact sequence of the read quotient

There is a canonical short exact sequence
`
0 → Λ/Λ' → Z^J / π(K) → im(∂_J) → 0.
`
The free right hand side has rank c−1, so this splits noncanonically over Z. In particular all finite Smith data come from the **relative** inclusion Λ'⊂Λ, not from the ambient index of Λ' alone. The cokernel is free in c−1 cut directions plus the entire relative winding quotient, including any rank loss.

Proof: a J-vector lies in π(L) iff it has zero net divergence at each component of G'. Necessity follows by summing original vertex equations over that component. Sufficiency follows by routing the induced zero-sum defects along a spanning tree of each component, with integral flows. Thus π(L)=ker ∂_J and ker(π|L)=L(G'). Map π(L) onto Λ/Λ' by taking the winding of an integral extension; different extensions differ by a circulation inside G', so the class is well defined. Its kernel is π(K), because if the winding lies in Λ' it can be subtracted using a surviving circulation without changing any read. Finally ∂_J has rank c−1 because the contracted graph is connected. This proves both exactness and the splitting assertion.

For a feasible prescribed winding b₀, first subtract any one integral reference solution with that winding, then apply the zero-winding sequence. Alternatively a proposed J vector must first pass divergence, and the winding of any extension must have class b₀ in Λ/Λ'. This is an exact marked integral extension certificate.

## Modular fiber size and ambiguity

Write r=rank K, d=rank Λ, d'=rank Λ'; put m=|J| and q=m−(c−1)−(d−d'). This q is the rank of the read map on K. If t_i>1 are the torsion invariant factors of Λ/Λ', then every nonempty fiber of reads of K/DK modulo any D≥1 has cardinality
`
                D^(r−q) × product_i gcd(D,t_i).
`
Indeed the nonzero Smith diagonal of π|K consists of the t_i and units through rank q. The r−q exponent equals rank L(G')−d', exactly the remaining free winding-zero rank. In particular a square full-rank choice of J recovers the determinant formula, but a singular rectangular read still contributes exact prime-specific invariant factors rather than just a zero determinant.

Example: four rings at a common root, with marked windings e₁,e₂,2e₁,3e₂, and read one edge on each of the first two rings. The full winding image is Z²; after deleting those two edges it is 2Z⊕3Z. Here c=1 and r=q=2. The ambiguity is gcd(D,6). Adding a physical bridge to a new leaf and including that bridge in J creates one new free cut direction in the read cokernel but does not change ambiguity among phases: a circulation has flow zero on the bridge. Adding an independent winding-zero ring instead creates a genuinely free ambiguity if the new ring is not read. This distinguishes missing observations from forced observations.

The exact sequence is over one common integer frame. It does not infer a cross-prime height estimate from the modular censuses.
