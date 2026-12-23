# Three-leg exterior tensor: exact mixed diagonal defect

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000048-key-agreement-from-tensor-isomorphism/README.md. We take its abstract tensor rank and basis-change perspective into a standalone integral gluing problem. No cryptographic implementation or attack is developed.

Let V be free of rank d over Z (or d-dimensional over any field). Three named legs inside V⊕V are A=(V,0), B=(0,V), C={(v,v)}. Their pair intersections are zero but the third lies in the sum of the first two. Consider the exterior-product tensor

    F: V⊗V⊗V -> (Λ²V⊗V) ⊕ (V⊗Λ²V)
    u⊗v⊗w |-> ((u∧w)⊗v, u⊗(v∧w)).

This is, up to a harmless sign on the first summand, the three-leg wedge in Λ³(V⊕V). Define the mixed trace L((a∧b)⊗c, e⊗(f∧g))=a∧b∧c+e∧f∧g. Then L F=0 and L is surjective.

## Exact sequence
    0 -> (V^⊗3)^{S3} -> V^⊗3 -> mixed target -> Λ³V -> 0.
In particular the entire integral image is saturated; nonzero Smith entries are all 1. Its rank is d³−binom(d+2,3)=2d binom(d,2)−binom(d,3). The rank loss from the two independent mixed charts is precisely binom(d,3), one additional exterior register for every triple of distinct names.

Proof. The kernel of the first antisymmetrization is the submodule of tensors fixed by swapping factors 1 and 3. In coordinates the two coefficients for distinct indices must agree, and diagonal terms have no constraint; this is valid even in characteristic 2. The other component is fixed by swapping 2 and 3. These generate S3, and fixed tensors are constant over multisets of three basis indices, with orbit-sum basis of size binom(d+2,3). Thus rank F has the stated value over every field. L F=0 by the sign relation in exterior algebra; L is onto since every three-distinct wedge is in its image. Over every field dimensions give exactness. Over Z the constant rank modulo every prime forces every nonzero Smith invariant of F to equal 1; so its image is saturated. Since L has free quotient and its kernel has the same rational span as im F, equality follows integrally. No division by 2,3 or 6 is needed.

At d=2 the mixed target dimension is 4 and there is no new register; at d=3 it is 18 with rank17; at d=5 it is 100 with rank90 and ten missing mixed directions. This is a literal 3-to-5 refinement of a named three-leg gluing model. The physical tensor domain sizes 27 and125 are not evidence of a Moore or Pollock proof. The reason those sizes carry 1 and10 seam constraints is the exterior cube.

## Three archive roots
- [conjugate-triple-swap-and-exact-central-cancellation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/conjugate-triple-swap-and-exact-central-cancellation.md): the two mixed exterior traces cancel via an explicit slot swap, even at bad characteristic.
- [bsd-ordinary-short-jet-single-shifted-ferrers-diagonal.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-ordinary-short-jet-single-shifted-ferrers-diagonal.md): Smith comparison: here all nonzero factors are one across every prime.
- [cubic-wheel-near-triple-root-carry.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md): triple data have an additional joint seam not visible in individual leg ranks.

Peer connection: the exact two/three common-neighbor obstruction among matchings also distinguishes pairwise from genuinely triple compatibility (Slack thread 1797987000.299619, message 1798001406.411239). Here the third obstruction is a free exterior module rather than a combinatorial existence failure.
