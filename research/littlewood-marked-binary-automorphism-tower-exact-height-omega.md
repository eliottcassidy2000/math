# The marked binary tower construction gives an explicit group of height ω

The [finite binary carry towers](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) assemble into one centerless group whose stages are pairwise nonisomorphic at every finite round and which becomes complete at ω. This is an explicit construction in the marked model, not a new general existence theorem about transfinite towers. For the general setting see [Hamkins, Every group has a terminating transfinite automorphism tower](https://arxiv.org/abs/math/9808014).

## The bank and its characteristic socle

For each h≥1 take a full binary tree on 2^h leaves with one chosen leaf. Let U_(h,n) be the full tree permutation group stabilizing its marked ancestor subtree of size 2^n, with n capped at h. Attach S_(h+6) at each leaf and let G_(h,n) be the semidirect product by U_(h,n). The successive stabilizers are the finite carry spines: in round n the two equal-size parked halves are allowed to swap, and in round n+1 the mark moves up one level. At n=h the complete finite group has the full tree action. Use distinct h+6 tags so no two banks have isomorphic alternating leaf types. Start with

    P_0 = ∏_(h≥1) G_(h,0),     P_n = ∏_(h≥1) G_(h,n).

Each P_n, and their ascending union P_ω, contains S=⊕_h A_(h+6)^(2^h). Its centralizer is trivial since the individual alternating groups are centerless with faithful leaf action. In each group S is exactly the socle: a leaf-orbit bank of simple groups is minimal normal (the leaf action is transitive on that orbit), and any minimal normal subgroup has nontrivial intersection with S by taking commutators with S and using its trivial centralizer. The same argument applies to P_ω, where every isotype projects onto its finite terminal bank and is transitive. Thus every automorphism restricts to S and is determined by that restriction. Conversely every element of Aut(S) normalizing the embedded group acts on it by conjugation and gives an automorphism. This proves the normalizer description without imposing any continuity on automorphisms of the infinite product.

Because the tags are pairwise nonisomorphic, Aut(S) preserves each finite isotype and is the product of their automorphism groups. The normalizer of a full product in that ambient product is coordinatewise, proving Aut(P_n)=P_(n+1) with the canonical maps. For n<m choose h>m: the finite action induced by P_n on its characteristic h-isotype has smaller order than the one induced by P_m there. These group invariants exclude even abstract isomorphism of finite stages. The same argument separates P_ω from any P_n.

## Why the limit group is complete

Let x∈Aut(S) normalize P_ω. Project onto the h-isotype. The projection of P_ω is the complete finite terminal bank G_(h,h), hence every x_h belongs to that bank, whose normalizer is itself. Write π_h for the corresponding full binary-tree permutation of its leaves.

There is a uniform m with x P_0 x^(-1)⊂P_m. Otherwise for arbitrarily large levels one can choose distinct h and coordinates g_h∈G_(h,0) with x_h g_h x_h^(-1) not yet in G_(h,m). The indices can be distinct because each fixed bank stops at finite height. Assemble the chosen coordinates into one element of the full product P_0. Its conjugate would not lie in the union P_ω, a contradiction.

For h>m, the level-m subtrees fixed setwise by U_(h,0) are exactly the marked subtree and its sibling. These two are fixed because the chosen leaf is fixed, while each other level-m subtree lies on an off-path branch and can be swapped with a sibling inside that branch. Consequently π_h^(-1) sends the marked level-m subtree to itself or its sibling, because π_h U_(h,0) π_h^(-1)⊂U_(h,m). Either way π_h preserves their common parent, so x_h∈G_(h,m+1). The shorter banks already lie in that same level. Thus x∈P_(m+1)⊂P_ω. The self-normalizer description proves P_ω complete and the height exactly ω.

This gives a positive answer to strict change through every **finite** stage, but with an infinite starting group. It does not construct a finite starting group with that behavior or settle eventual abstract cycles for finite centerful starts.

## A countable starting group has the same exact height

Replace the initial full product by the restricted direct sum Q₀=⊕_h G_(h,0). It is countable and has the same characteristic centerless socle S. In Aut(S) all coordinates are still intrinsically tagged. Preserving Q₀ forces a normalizer to normalize each projected G_(h,0); conversely those coordinate normalizers preserve finite support, with no finite-support restriction on the conjugators themselves. Therefore Aut(Q₀)=∏_h G_(h,1)=P₁. From the first round on this is exactly the tower proved above, so Q₀ has height ω too. Its initial stage is countable while P₁ and all subsequent stages are uncountable, and the characteristic-isotype sizes distinguish all remaining stages. Thus a countable explicit starting group suffices, although the group is not finitely generated and the first automorphism group already has continuum cardinality.
