# Old scores turn asymmetric apex-report errors into constant-weight coding

December 10, 2026. Combine [the exact three-word distance with old scores](tournament_apex_three_word_distance_with_scores_20261210.md) with [the asymmetric fault model without scores](https://github.com/eliottcassidy2000/math/commit/12991a1bacdd1d55d9d805a62db2bd657b30071e). We keep the old labeled scores and old cyclic triples exact. As there, let \(g_*\) be the least number of nonconstant columns on any three distinct vertex labels' contact words in a fixed bank on \(n\ge3\) vertices.

**Balancing fact (also independently noted by [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796913360325769)).** For one apex let \(S\) be the old vertices it beats. The number of its cyclic triangles is exactly
\[
    \sum_{v\in S}\operatorname{outdeg}(v)-\binom{|S|}{2}.
\]
Indeed the cycle uses an old arc from \(S\) to its complement, and summing outdegrees counts such arcs and precisely one old arc per internal pair. Hence the set of valid reports in any old fiber has constant cardinality in each column. Distinct valid reports in a column are therefore incomparable under inclusion. This depends on the exact scores, not on the fingerprint or noise randomness.

Allow up to \(a\) arbitrary false whole reports, \(e_-\) whole reports that may only delete cycles, \(e_+\) whole reports that may only insert cycles, and \(u\) recognized erased whole reports. A report is charged to just one permitted type. The exact universal bank condition is
\[
                g_*>2a+e_-+e_++u.
\]
Indeed if two valid but unequal reports differ at a nonerased coordinate, reconciling them requires either an arbitrary corruption on at least one side, or the same one-sided operation on both sides. The latter follows from incomparability: mixed signs would require a nested pair of reports. Across the coordinates the two candidates together have at most \(2a\) coordinates available in the first category. The second category consumes one deletion budget on each side (use the intersection) or one insertion budget on each (use the union). Conversely allocate at most \(u\) erasures, at most \(a\) arbitrary corruptions on each side, and then joint intersections and unions in the indicated numbers: this reaches a common observation whenever the report distance is at most \(2a+e_-+e_++u\). The exact worst report distance is \(g_*\), witnessed by a reversible cyclic triangle.

For faults charged to *individual triangle bits* instead, use budgets \(a,e_-,e_+,u\) in units of bits. There the exact universal condition is
\[
             2\bigl(g_* -a-e_--e_+\bigr)_+>u .
\]
To see this, two candidate added bit strings have the same total weight, so there are \(h\) disagreements of each direction, with \(h\ge g_*\). A deletion on the first and an insertion on the second reconcile up to \(e_-+e_+\) of the first direction; the other candidate's deletion and the first candidate's insertion pay for the other direction. The two arbitrary-error budgets can jointly pay at most \(2a\) further bits, allocated one per direction per unit of \(a\) if desired. Both directions have the same residual size, so the minimum required erasures are exactly \(2(h-e_--e_+-a)_+\). Again the cyclic triangle attains the bound. The two displayed conditions are different because a single bit is comparable to the other value at its coordinate, whereas whole distinct constant-weight reports are not.

## When contacts may depend on the old deck

If the bank can be chosen after seeing the old data (and even if feedback is permitted), the exact worst-case whole-report budget for \(n\ge3\) is \(2a+e_-+e_++u+1\). Use [the tree-aware apex](tournament_apex_reconstruction_without_old_gram_20261210.md) and repeat it. Its true report has known weight by the balancing identity. A report of incorrect weight is discarded: in particular every actually changed one-sided report is detected. At most \(e_-+e_++u\) such losses need to be budgeted besides the \(a\) arbitrary replacements (discarding an arbitrary replacement only helps the majority), so majority among reports of the proper weight recovers the exact report. Conversely for a two-completion old deck, an adversary can answer the first \(u\) queries by erasure, the next \(e_-\) by intersection and \(e_+\) by union of the two prospective reports at the chosen contacts, and the remaining \(2a\) reports as the two candidates for \(a\) queries each. This transcript is possible under both candidates even with adaptive queries, giving the lower bound.

For example on 16 vertices, one deletion-only whole report can be corrected with exactly four fixed apices (put each vertex at a distinct four-bit word), rather than five for one arbitrary false whole report. The same four suffice for one deletion-only individual bit; the equality for this small budget should not be mistaken for equivalence of the two noise models at larger budgets.
