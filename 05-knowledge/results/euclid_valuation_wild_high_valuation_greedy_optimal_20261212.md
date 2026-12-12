# Exact noisy wild quotient via highest-valuation greedy

In the physical p-option valuation tree of depth d, retain e unit digits with 2<=e<d, modulo any tame scalar subgroup (including the trivial subgroup). A nonzero word has label (valuation, tame orbit of the first min(e,d-valuation) unit digits), and zero has a separate label. With k wrong replies and s flagged erasures, the optimal worst-case cost is

    (p-1)e + pk + s.

Neither the count nor the error overhead depends on d. This closes the gap left by [Shannon's two-stage policy](https://github.com/eliottcassidy2000/math/commit/4e8d5f9e28e7b41dd1f07582ba2091b28c061ddc), using a different tie-break in the allowance rule. Depth e=1 or tame e=d are separate boundary cases.

## Rule and pair accounting

Use [Gauss's allowance decoder](https://github.com/eliottcassidy2000/math/commit/f80894c67eb2b0404b12df02e58797109af5eeb8): query a live physical word of highest remaining allowance, but break ties in favor of **higher valuation** (give zero valuation d). Within a valuation ties are arbitrary. Stop when all live words have one label. Compare any two live words A,B of different labels at the end of a transcript. Let l be their common prefix length. The common-honest probes (honest for both) are in the fringes of their shared path: p-1 subtrees branching off at each of the l common digits and p-2 off their split.

Fix W in {A,B}. One common-honest probe in a fringe decreases the allowance of every leaf of that fringe relative to W by one. A subsequent common-honest probe in the same fringe requires that a report false for W fit a leaf there for each unit of lost allowance. Hence a fringe normally gets one initial uncharged probe, and later probes are charged to false reports whose consistency sets meet it. But if all leaves of a fringe have strictly *lower valuation* than W, even the first probe requires a charge: to be chosen over W, the fringe word must have strictly larger allowance. This is the only change to Gauss's proof.

If b reports are false for both words, n_W false only for W and n_* false only for the other, a report false for both can intersect at most p-1 fringes, while one false only for W can intersect at most p-2. This is the prefix-annulus argument: above the split an annulus excluding the common child can meet p-1 fringes, at the split an annulus including the other word meets only the p-2 other children, and any deeper off-path annulus lies in a single fringe. Thus the length of an ambiguous transcript is at most

    (# fringes allowed an initial probe) + pb + (p-1)n_W + n_*
      <= (# fringes allowed an initial probe) + pk,

since each word has at most k false replies.

- If the valuations differ, choose W of higher valuation. Here l is the smaller valuation. All the fringes, including p-2 at the split, have lower valuation than W. None gets a free probe, so the ambiguous transcript length is at most pk.
- If both have valuation v, the (p-1)v fringes branching off their shared zero prefix all have lower valuation than either. The remaining number is (p-1)(l-v)+p-2. The two labels differ, so l<=v+e-1 (or an earlier cutoff at physical depth). Thus at most (p-1)e-1 fringes get a free probe.

Combining, after (p-1)e+pk nonerased replies no distinct labels can survive.

## Lower bound and sparse implementation

For completeness, use [Shannon's previous lower bound](https://github.com/eliottcassidy2000/math/commit/b0dc99d3cd9e4aa2161b526e1a68736a39dac279): after seeing the first center choose a valuation shell of full retained depth different from its valuation, possible because e<d. The first report can be truthful and constant across the chosen shell. Then p-2 further queries can be answered truthfully while leaving one of its p-1 nonzero unit children completely untouched. Within the child the tame quotient is injective in the remaining e-1 retained digits. The labelled lower bound (p-1)(e-1)+pk applies with all lie allowances intact. Physical queries beyond the retained depth do not weaken this argument: for the adversary it suffices to fix a common physical tail after the retained digits, so every such query induces a retained prefix query or one of its fixed extensions. Add the first p-1 wasted probes. Erasures are additive by retrying and, for the lower bound, front-loading them.

The sparse best-two certificate works with this priority: visit the zero child first along an all-zero prefix, then use any fixed tie order in a nonzero valuation shell. It still has at most 1+Qd explicit nodes after Q probes and does not need to enumerate any orbit's physical lifts.
