# Pooling the five-slot-safe limit gives weighted Delannoy numbers

Fix only old shore sizes m,n, not their Ferrers orientation. Count all labelled orientations on three shores (m,n,k) with no directed four-cycle, then take the fraction that also have no directed five-cycle. This pools the old orientations weighted by their attachment counts; it is not an unweighted average of their conditional fractions.

As k→∞ this fraction tends to
`D(m,n) / binom(m+n,m)^2`,
where D is the weighted Delannoy number with horizontal and vertical step weight 1 and diagonal step weight 2:
`sum D(m,n)x^m y^n = 1/(1-x-y-2xy)`.
The error is O(((m+n)/(m+n+1))^k) for fixed m,n.

## Proof

The [full-chain boundary swap law](https://github.com/eliottcassidy2000/abstract-structures/blob/7d96e9e703e7d4a1b8d08368ef3001e81b48a72b/concepts/pollock-local-vs-global/ferrers-cut-chain-five-slot-boundary-swaps.md) (or [full-chain counting proof](./pollock-ferrers-growing-shore-five-cycle-safe-limit.md)) says that the admissible full chains come from an old topological word with a set of disjoint adjacent opposite-color swaps. The longest chains govern the exponential leading terms by surjection counting.

Across all old Ferrers orientations, every word of the m+n labelled old vertices provides a unique pair (old graph, topological word) by orienting every cross-shore pair forward. Thus there are m!n!·binom(m+n,m) such pairs. The [two independent cut theorem](https://github.com/eliottcassidy2000/math/blob/89b57c34585960746b87293f376382917f233472/research/pollock-joint-ferrers-cut-chains-acyclic-asymptotic.md) multiplies the full-chain count of each old graph by a further binom(m+n,m) when only four-slot safety is required.

For five-slot safety, ignore label order within each shore temporarily, and mark a matching of adjacent unlike letters in the old word. A marked pair compresses to one dimer with two internal orientations, AB or BA; every unmarked letter is a monomer. Decompressing restores both the old word and its set of disjoint swaps. Counting ordered monomers and dimers gives the displayed generating function, and restoring names multiplies by m!n!. Cancelling that common factor proves the limit. Equivalently,
`D(m,n)=sum_{j} binom(m,j) binom(n,j) 3^j`:
expand 1/[(1-x)(1-y)-3xy] as a geometric series to see this second form.

## Balanced old shores

On the diagonal the generating function is
`sum_{n≥0}D(n,n)t^n = (1-8t+4t²)^(-1/2)`.
Indeed take the constant term in z of 1/(1−2t−z−t/z), or use the even central binomial series. Put λ=4+2√3 and λ'=4−2√3. The coefficients of the factor (1−λt)^(-1/2) are asymptotic to λ^n/√(πn); convolution with the other factor contributes (1−λ'/λ)^(-1/2), since λ'<λ and its coefficients decay geometrically after rescaling. Stirling's formula then gives the sequential limit estimate
`D(n,n)/binom(2n,n)^2 ∼ sqrt(π n/(1−λ'/λ))·(λ/16)^n`.
This is k→∞ first with fixed n, then n→∞. It does not justify an interchange of limits. For orientation, the pooled limits for m=n=1,2,3 are 1, 11/18, and 17/50. This counts majority-rule marked CRT banks before choosing axis signs, not finite integer Pollock representations.
