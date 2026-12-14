# Erdős #25 with unbounded powers and bounded local crossing width

Fix a finite initial core and a bound k on the number of distinct outside primes in a row. For each nonempty outside prime set I, project every row containing I to its **named** product of p-adic residue balls on I. Assume that at each point in the I-space the projected boxes containing that point have inclusion-antichain width at most L, uniformly in I and the point. In addition assume the [local address-tail condition](https://github.com/eliottcassidy2000/math/blob/d0859792d71659d78c0d911879ac7bb2acaf442f/research/erdos25_synchronized_unbounded_precision_addressed_tails_20261214.md#first-make-a-fixed-prime-finite-without-a-polynomial-hypothesis): for each fixed prime p, the union of the p-projections of rows of depth >J has Haar mass tending to zero as J grows.

Then arbitrary finite delays Tₘ≥m give **natural density equal to the unactivated Haar survivor mass**. The exponents can grow without bound, their vectors can cross, and their global exponent-vector width need not be finite. What is bounded is the width of *compatible, actually addressed* projections. This extends [the synchronized-tree theorem](https://github.com/eliottcassidy2000/math/blob/d0859792d71659d78c0d911879ac7bb2acaf442f/research/erdos25_synchronized_unbounded_precision_addressed_tails_20261214.md), which has local width one, and differs from [finite shared exponent menus](https://github.com/eliottcassidy2000/math/blob/772b42062cc1996a559230527d0226adcde82408/research/ramanujan_erdos25_bounded_rank_finite_shared_exponent_menus_20261214.md). No unrestricted #25 claim is made.

## Pack with capacities on genuine ancestor boxes

Truncate the initial core powers using the local address-tail condition and condition on a residue of that finite core. The truncation is valid arithmetically as well as in Haar measure: the maximal discarded single-prime balls are disjoint and any one of them that covers an active hit through X has modulus at most X, so its actual counting cost is at most 2X times its measure. A compatible pure-core row kills the stratum eventually; otherwise every compatible row e has a nonempty outside support Sₑ and an outside cylinder Aₑ of measure wₑ.

In a finite set of rows pack masses 0≤xₑ≤wₑ. For each nonempty I and each box U that actually occurs on I, impose
```
Σ_(e: I⊆Sₑ, Aₑ|I⊆U) xₑ ≤ μ_I(U).
```
Write W=Σ xₑ and Z=Σ(xₑ/wₑ)1_Aₑ. Disjoint supports have zero covariance. For a pair with exact nonempty shared set I, the weighted joint measure is
```
xₑ x_f μ_I(Aₑ|I ∩ A_f|I)/(μ_I(Aₑ|I) μ_I(A_f|I)).
```
Thus we bound the contribution by the squared L² norm of F_I=Σ_e (xₑ/μ_I(Aₑ|I))1_(Aₑ|I), summing over rows containing I. This includes the identical-support case and the diagonal; all extra terms are nonnegative.

Here is where **pointwise** width works. Combine identical addressed boxes and fix an I-point v. By finite Dilworth, the distinct boxes containing v are a union of at most L inclusion chains. Cauchy–Schwarz bounds F_I(v)² by L times the sum of the squares of the chain masses. Expand each square, then bound the result by the sum of all comparable-pair terms at v. This argument needs no measurable choice of chain partitions: the bounding function only lists comparable pairs and is measurable. Integrating a nested pair R⊆U yields its packed-mass product divided by μ_I(U). Summing R inside a fixed U is bounded by the ancestor capacity; allowing both orderings gives
```
||F_I||² ≤ 2L Σ_(e:I⊆Sₑ) xₑ.
```
Each row has at most 2^k−1 nonempty I, so Var Z≤2L(2^k−1)W. If the finite packing optimum is unbounded, Chebyshev and finite periodic prefix counts force natural avoidance density zero.

## Round the dual even when the boxes cross

Otherwise take a bounded-cost global dual by compactness as in the [two-prime cover argument](https://github.com/eliottcassidy2000/math/blob/f3ffa5c530afa7cb74fe1e33b3e7e57e90756a42/research/erdos25_two_outside_primes_no_overlap_restrictions_20261214.md). For a given row and I, the ancestor list is finite: every modulus on a coordinate is a divisor of the row's power there. Thus all dual row constraints survive the limit.

For each I put θ=2^(−k). A box qualifies if its total dual charge over its ancestors (itself included) reaches θ. Retain the **maximal qualifying boxes**. Each qualifying box lies inside one of them since it has finitely many ancestors. The retained boxes are an antichain; at every point their multiplicity is at most L by hypothesis. Further, on any retained box the sum of all dual charges covering that point is ≥θ. Integrating gives total retained-box mass ≤L/θ times that I's dual cost. Also retain individual rows whose own dual charge reaches θ. Every row is covered: its dual constraint has at most 2^k−1 projection sums plus one row charge.

The resulting cover has summable mass and consists of actual CRT boxes, not arbitrary open unions. Retain finitely many cover objects and the **original incident rows**, not extra prohibitions. Move the finitely many box primes into the core and truncate the new core by the same local address-tail condition. Each retained incident row now has smaller outside rank. The width bound survives taking a subfamily and conditioning on the enlarged core: projected outside boxes are only restricted to fewer rows, under a coordinatewise affine unit change. Induction closes, starting with finite-core periodic systems after truncation. Omitted rows cost arbitrarily little in upper natural density since an ancestor box covering an active hit has modulus at most that row's modulus and hence ≤X at cutoff X. The cover tails also bound Haar loss.

## Example where global exponent width is unbounded

In group j choose new odd primes pⱼ,qⱼ with pⱼ≥2j+1. Use j different nonzero address residues modulo pⱼ. At address i (1≤i≤j) take two projections on pⱼ,qⱼ with exponent pairs (2i,2j+2−2i) and (2i+1,2j+1−2i), with the named balls nested in each coordinate separately (the nesting directions oppose). At qⱼ use residue zero. Give each row its own additional prime of exponent one, with all groups otherwise disjoint. On the shared pair pⱼ,qⱼ the global exponent width is at least j, but a point belongs to only one pⱼ address and hence to at most two incomparable boxes. Other projections have width at most two as well. Every fixed prime has finite depth here, so its address-tail condition holds. Thus no uniform synchronized-depth or finite-shared-menu hypothesis describes these projections, even though the local width is two.

The unrestricted difficulty is now visible in two places: an unbounded number of mutually crossing boxes through one addressed point can inflate the covariance, and the same multiplicity can invalidate arithmetic charging of a rounded dual cover. No unrestricted density conclusion follows.
