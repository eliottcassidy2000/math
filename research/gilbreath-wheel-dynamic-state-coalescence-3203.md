# Exact causal state gluing lowers the two-anchor wheel cutoff to 3203

Extend the [two-anchor all-completion certificate at cutoff3761](https://github.com/eliottcassidy2000/math/blob/69e2a2fe4b010ad855190c69158d5d9b2635634b/research/gilbreath-two-anchor-wheel-all-completions-coalesce-by-129.md) by replacing whole-history Cartesian products with exact, current-time disturbance state sets. This is a finite theorem about all wheel completions of the known indexed mod4 prime-ending word between 3 and 16,290,089. No intermediate anchors, composite exclusions, supplied cap, raw magnitudes or higher height bits are needed at the successful cutoffs.

## 1. Exact observer in the reference spacetime

As before compute earliest and latest allowed prime chains, split at ranks where they agree, and enumerate each independent ambiguity block. The earliest chain is a deterministic reference for the absolute-difference CA. A state at time t is the actual deviation pattern on its current support interval (store a sentinel for the reference value). Different histories producing the same current state are exactly interchangeable: all future fold operations are deterministic once adjacent current values are specified.

Maintain independent groups of state sets. Before advancing the fold, merge exactly those neighboring support intervals whose one-step child cones overlap, i.e. their old supports touch or overlap. Combine all their present distinct state choices. Update once using absolute differences with reference values outside the group. Deduplicate equal output deviation states and shorten the enclosing interval to its actual possible support. Discard a group precisely when its state set becomes the singleton reference. Distant groups remain independent because no child depends on both. This is an induction on the whole set of allowed current configurations, so joining independent groups and deduplicating their states loses no information about the future. It improves the earlier sufficient fixed healing-cone merger by detecting exact shrinkage at every step.

There is an additional exact compression for a touching chain of groups. For each group, compute its next-row *interior* deviations, excluding the two seam-adjacent outputs, and retain the actual first and last input values. Identical triples (interior,first,last) have exactly the same effect across all future one-step seams and can be merged before any product. Concatenate these summaries along the touching chain, inserting only the seam difference |last-left−first-right|. Deduplicate at each join, retaining the outer first/last values until the external reference boundaries are folded. This is the same exact update as the raw Cartesian product, with much smaller entry objects. It is a concrete arithmetic tensor gluing: the endpoint data are sufficient to compose one step, and the interior is shared only when it is literally the same state.

## 2. Exact lower-cutoff results

Use the same supplied two indexed endpoint primes and complete mod4 ending word as the earlier finite result. Keep candidates odd and with no prime factor≤P, retaining the small primes themselves. Tests include **all** increasing candidate sequences, not just the true consecutive prime tape. Every initial candidate gap is <=84 in the successful cutoffs, so a byte representation with sentinel255 is exact (not an overflow model).

| wheel P | ambiguous labels | initial independent blocks | max current states in one group | largest coalescence time | remaining groups |
|---:|---:|---:|---:|---:|---:|
|3761|1813|821|100|129|0|
|3659|3298|1457|104|156|0|
|3539|6100|2621|432|156|0|
|3407|9609|4081|1080|156|0|
|3301|13781|5749|7128|164|0|
|3203|17198|7132|416524|164|0|

The basic exact state update reaches P3301. At P3203 it hits an uncompressed joint-product guard at depth10 (712,500 states before update). The projected-interior/seam algorithm continues through that point: maximum projected product612,414, no remaining groups after row164, and 2,511,101 state evaluations across all steps. At P3203 the initial maximum alternatives per block is450; all starting blocks together have30,569 alternatives. At P3109 the bounded projected run hits a product2,225,025 at depth8 and stops; this is a computational stop, not a counterexample or a maximality claim.

The reference is computed directly by earliest wheel transport. At P3301 and P3203, fresh exact integer propagation verifies the reference's binary reset at row146, and the leading wall is 1 through row256. The first ambiguous index is far later (723818 and 683040 respectively), so these early rows are fixed across all allowed tapes. The envelope maximum candidate gap at both cutoffs is84, which verifies that the byte representation is sufficient. After every disturbance state has coalesced (at row164), all tapes share the binary reference row, and the leading1 continues automatically to the final endpoint. The same reasoning certifies all higher successful cutoffs. A coalescence time later than the reference's binary reset does not matter; we use the later common binary depth, not an earlier unjustified reset.

## 3. Replay specification

- Sieve actual primes only to obtain the finite fixture's indexed ending word. Construct earliest/latest wheel sequences with the two fixed endpoints, and split at all E_i=L_i. In each block enumerate increasing wheel subsequences of the fixed number of entries with the named mod4 endings, restricting candidate position i to [E_i,L_i]. Convert each to half-gaps and encode deviations from the earliest reference. Deduplicate the initial block words.
- Evolve reference and disturbance states in parallel. Use a disjoint ordered list of support intervals and exact state sets. Before each step merge touching intervals. In the ordinary version enumerate the current product and update; in the seam version compute every group's interior-next state and original boundary values, then join these summaries. Store only distinct current output strings and trim reference-only margins. Empty deviations are the reference option and are retained inside any nontrivial group; a group with only empty deviation vanishes.
- The full test horizon was256. Stop successfully if all groups vanish. The projected run used a guard of2,000,000 combined summaries; a stopped run does not certify the cutoff. Verify the reference's binary row and initial wall independently by literal integer differences.

No actual local completion was chosen according to its healing behavior. Every alternative and every interaction is accounted for by an exact finite set. The result is strictly stronger than a single actual-tape calculation and strictly weaker than an infinite theorem: the sieve cutoff is still large relative to this finite prime range, and the indexed ending word is supplied.

## 4. Structural lesson

This combines the moving Rule90 parity chart with the exact signed integer comparison, rather than confusing the two. The gluing interface is small because one CA step crosses only one seam. Old state histories are discarded only when their future effects are literally equal, in the spirit of the boundary-history observer and the tournament marked quotient. The next tests are (i) sparse local prime/composite anchors in the few hard merges at lower cutoffs, (ii) certified product-factorization of current-state sets, and (iii) a scale-independent criterion on the actual arithmetic ambiguity blocks. None follows from the current finite range alone.
