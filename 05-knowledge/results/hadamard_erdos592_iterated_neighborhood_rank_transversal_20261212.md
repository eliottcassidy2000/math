# A multiscale blue-neighborhood obstruction for Erdős #592

The target is the first unresolved ordinal Ω=ω^(ω³) in [Erdős #592](https://www.erdosproblems.com/592). This note is a necessary condition on a negative witness; it does not assert Ω→(Ω,3)^2. It complements the repo's previous [triangle-free reframe](../../01-canon/theorems/THM-453-erdos-592-triangle-free-reframe-and-tile-dictionary.md) and the recent Golay symmetry check: a local inventory can be large without being spread across the relevant ordered joins.

## Smallness across a marked hierarchy

For a finite sequence of nonzero additively indecomposable ordinals λ_1,…,λ_k<Ω, build an ordered block of type Λ=λ_1…λ_k, as a hierarchy of λ_k subblocks of type λ_1…λ_(k−1). Define small subsets of a λ_1-block to be those of order type <λ_1. Recursively, a set is small in a λ_j level if the set of subblock indices on which it is *not* small has order type <λ_j. This is the iterated ordered version of the cut test; it is not a cardinality condition.

At every level the small sets form a proper ideal closed under finite unions. At the bottom this uses additive indecomposability: a finite union of sets of type <ω^ξ still has type <ω^ξ (bound by their finite natural sum). Inductively a bad subblock for a union must already be bad for one of its terms. Properness follows by testing the full block.

Since Ω is multiplicatively indecomposable, Λ·Ω=Ω. Partition Ω into Ω consecutive marked blocks of type Λ. If every vertex x has blue neighborhood small in **each external marked block**, the coloring has an independent set of type Ω, with exactly one chosen vertex in each block. Enumerate the blocks by natural numbers in any order. At the finite stage for block B, the previously chosen points forbid a finite union of small sets in B, which is still small. Pick one point outside it. Their resulting ordinal order is the block-index order Ω. No triangle-freeness is needed for this implication.

## A sparse obstruction among the blocks is still insufficient

Let Full(x) be the ordered set of block indices j on which N_blue(x)∩B_j is *not* small. Even if Full(x) is never empty, a uniform order-type bound θ<Ω on all Full(x) still forces an independent set of type Ω. Take an additional outer packet of μ consecutive blocks for some additively indecomposable θ<μ<Ω. There are Ω such packets (Λ μ·Ω=Ω). At a finite stage, first choose a block inside the next packet outside the union of the finitely many older Full(x), then choose a point outside the finitely many small neighborhoods in that block. Thus a negative witness must have unbounded Full(x) ranks for **every** fixed block hierarchy, on every induced copy of type Ω.

For a two-level example take λ_1=ω, λ_2=ω². Having infinitely many neighbors in one small block, or even in some outer blocks, is not enough: a full contact needs infinitely many neighbors in a set of subblocks of order type ω². A uniformly bounded set of such full contacts per vertex is still insufficient. This is a necessary arithmetic/tree-grid diagnostic for any proposed negative construction and involves the actual shared selector, not just the size of a fiber. Arbitrary triangle-free colorings are not shown to satisfy its hypotheses.
