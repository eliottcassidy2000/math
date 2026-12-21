# Explicit exclusion of cubic Boolean gauges on large prime-power odd slabs

Combine [Hardy's Pascal ceiling](./hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md) and [Shannon's prime-power support floor](./shannon-prime-power-halfweight-boolean-gauge-junta-obstruction.md) with an explicit sum of transposition influences. No unspecified junta threshold is needed.

**Claim.** For odd prime-power half-weight m≥93, no real Boolean function f:{m-subsets of [2m]}→{−1,+1} of degree at most 3 can be orthogonal to the coordinate indicators. For the **intersection-parity** sign kernel, if also m=2^a+1, every regular gauge is therefore a coordinate gauge. In particular this argument resolves the parity-gauge question at 257 and 65537. It does not reach 5 or 17. This is not a statement about primality of other Fermat numbers or the distinct geometric majority kernel.

## Lower bound from the coordinate classes

Say i~j when the transposition (ij) preserves f. Conjugating transpositions shows this is an equivalence relation. A class of size at least m would imply that f depends on at most m named coordinates: permutations of that class are irrelevant once the other coordinates are fixed. Pad the support to exactly m coordinates and fix one of the named coordinates absent. The remaining sum of f over this fiber is zero by orthogonality to constants and coordinate indicators. For each fixed assignment with j occupied support coordinates its multiplicity is binom(m,j), and j≤m−1. Modulo the prime under m, all terms except j=0 vanish, leaving ±1. Thus each equivalence class has size at most m−1. The largest possible within-class pair count is attained at sizes m−1,m−1,2 by convexity; there are at least m²+2m−3 active transpositions.

Define I_ij=(1/4) E[(f−f∘(ij))²]. Conditional on x_i≠x_j, the switched difference is the value up to sign of a nonzero polynomial of degree at most 2 on the balanced (m−1)-slice on 2m−2 remaining variables. For a nonzero polynomial of degree at most d on a balanced r-slice, the nonzero fraction is at least binom(2r−2d,r−d)/binom(2r,r). To see it directly, if not constant choose a nonzero transposition derivative. For each reduced assignment on which the derivative is nonzero, at least one of the two one-in-one-out lifts is nonzero. Induct; a constant nonzero function already meets the bound. This also gives the balanced case of [the standard distance lemma, as stated in Lemma 2 here](https://drops.dagstuhl.de/storage/00lipics/lipics-vol334-icalp2025/html/LIPIcs.ICALP.2025.11/LIPIcs.ICALP.2025.11.html).

Each of the two reduction factors on a balanced slice is s/[2(2s−1)]>1/4, and the initial split probability is m/(2m−1)>1/2. Since f is ±1, each active I_ij is strictly greater than 1/32.

## Contradiction with the degree budget

The Johnson transposition Laplacian L=Σ_(ij)(I−(ij)) has eigenvalue j(2m+1−j) on level j (e.g. [Filmus–Ihringer, equation (1)](https://www.cs.toronto.edu/~yuvalf/const_degree.pdf)). Directly, its action on a containment indicator for a j-set is j(2m+1−j) times that indicator minus a combination of indicators for (j−1)-sets. Hence Σ I_ij=(1/2)⟨f,Lf⟩ ≤3(m−1) for degree at most three and E[f²]=1. The lower bound would instead give

    Σ I_ij > (m²+2m−3)/32 ≥ 3(m−1)   for m≥93,

since the difference after multiplying by 32 is (m−1)(m−93). This proves the claim. Hardy's ceiling permits only odd levels 1 and 3 at m=2^a+1; [the exact odd-layer spectrum](./shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md) separates the levels and classifies the coordinate gauges. The exclusion is a comparison between a prime-power locality floor and a real spectral energy ceiling, not a comparison between the numeric values of two unrelated gauges.

## Sharper follow-up

[Euler's integral missing-coordinate read](./euler-prime-power-gauge-obstruction-without-a-junta.md) proves the stronger degree cutoff 2d<m, and therefore also excludes the cubic gauge at m=17. [The six-coordinate construction](./erdos-ten-coordinate-cubic-boolean-gauge.md) attains degree 3 at m=5. The influence argument above is an independent, weaker route.
