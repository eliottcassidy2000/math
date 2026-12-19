# Weighted zero-product matching has no collective Hall deficit

Extend the [weighted balanced-shape calculation](./floor-valuation-global-smith-and-weighted-zero-product-matches.md) and [unweighted complement rule](./euler-zero-product-atom-matching-complement.md) to every composite n. On the left take all actual residues of prime additive order; on the right take all actual residues with proper nonsquarefree additive order. Connect by zero product.

For each prime ℓ|n put M_ℓ=n/ℓ and B_ℓ=M_ℓ−rad(M_ℓ) (with rad(1)=1). The exact number of left residues left unmatched in a maximum matching is
```
Σ_(ℓ|n) max(0,ℓ−1−B_ℓ).
```
Thus the separate one-type capacity tests suffice: no new deficit can arise by pooling types.

**Proof.** The ℓ-neighborhood consists of all residues of nonsquarefree additive order d dividing M_ℓ. Its size is Σφ(d)=M_ℓ−rad(M_ℓ): the full divisor sum is M_ℓ, and restricting to squarefree divisors gives the product of 1+(p−1) over the prime support. This proves the lower bound separately on each source type. If M_ℓ is squarefree, that type has no neighbors.

For every nonisolated ℓ with φ(M_ℓ)≥ℓ−1 reserve the private block of order M_ℓ. The reserved blocks are distinct. There is at most one prime t with φ(M_t)<t−1, even before excluding isolated types: for t≠ℓ, M_t is divisible by ℓ, so φ(M_t)≥ℓ−1. If the exceptional t is nonisolated, it has exponent one in n (otherwise φ(M_t)≥t−1). Every neighbor of t therefore has order prime to t, while every other reserved block M_ℓ has order divisible by t. Match t against its entire free neighborhood up to its supply, and all other nonisolated types against their private blocks. Equality follows.

On p²qr this gives the same explicit shortage as the shape-specific proof; on p³ the perfect left matching is automatic. More generally any capacity shortage at a nonisolated type must occur at the largest prime factor, since φ(M_t)≥ℓ−1 for any larger prime ℓ. This is a genuine weighted refinement of F=U+S: the obstruction is an isolated type or a single oversized prime population, never a coalition of individually feasible types.
