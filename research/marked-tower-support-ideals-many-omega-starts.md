# One height-ω tower has maximally many nonisomorphic starts

Start from the [distinct-tag binary banks](https://github.com/eliottcassidy2000/math/blob/704336e8a519dfc8d8e66ffbe5c5963a5189f19f/research/littlewood-marked-binary-automorphism-tower-exact-height-omega.md) G_(h,0), with complete-stage product levels P_n. The full product and the direct sum were two different starts with common first automorphism group P₁. In fact 2^𝔠 pairwise nonisomorphic centerless starting groups of cardinality 𝔠 all have that same next level and exact height ω, where 𝔠=2^ℵ₀. This is the largest possible number of isomorphism types at cardinality 𝔠.

## Arbitrary support ideals give the same next level

Let I be any ideal of subsets of the positive integers containing every finite set; the full powerset is allowed. Set

    G_I = {g in ∏_h G_(h,0) : {h : g_h ≠ 1} belongs to I}.

Closure under products and inverses follows from the ideal axioms. The common direct-sum alternating socle S is contained in G_I. It is exactly the socle for the same reason as in the product and sum: each simple orbit product is a minimal normal subgroup, using the full projection onto each bank, and every minimal normal subgroup meets S by the trivial centralizer. Hence G_I embeds faithfully by conjugation in Aut(S), and its abstract automorphisms correspond to the elements of Aut(S) that normalize the embedding.

Because the tags are distinct, each isotype of S is intrinsic. An element normalizing G_I must normalize every coordinate image G_(h,0), so belongs to the same full product ∏_h G_(h,1) as before. Conversely any vector of coordinate normalizers preserves *every* support set exactly and hence normalizes G_I. Thus Aut(G_I)=P₁. From the first finite stage onward, both the groups and canonical inclusions are the fixed product ladder; the proof that its ascending union is complete gives height ω. G_I differs even abstractly from each later stage because the order of its induced action on an intrinsically tagged bank is smaller than that at any given positive step for sufficiently tall banks.

## The isomorphism type remembers the ideal

Any isomorphism G_I→G_J restricts to an automorphism of their characteristic socles. It leaves each isotype setwise fixed and intertwines the induced actions on that isotype. Each finite bank acts faithfully on its own isotype, so the set of h for which an element acts nontrivially there is exactly its coordinate support. Thus an isomorphism preserves the family of realized supports. Every set in I is realized, by choosing a nonidentity element in every indicated bank, and similarly for J. Therefore G_I≅G_J iff I=J.

For the count, take the continuum many infinite branches of a countable binary tree and identify each branch with its set of vertices. Distinct branch sets meet only finitely. For every nonempty subfamily, generate an ideal from its branches together with the finite sets. An omitted branch cannot be covered modulo finite by a finite union of selected branches, so distinct subfamilies give distinct ideals. There are 2^𝔠 such ideals. Each corresponding group contains every element supported on one infinite branch and hence has cardinality 𝔠, while the full ambient countable product of finite banks has at most that size. The number of group structures on a set of size 𝔠 is at most 2^𝔠 by counting multiplication tables, giving sharpness. The finite-support ideal separately recovers the countable start.

The coalescence concerns infinite marked groups. It neither gives finite starting groups of height ω nor addresses finite centerful loops.
