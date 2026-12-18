# The square-threshold lane extends from 15 through 23 erasures

For τ≥32, the full 2τ-site inverse-Pascal parity lane with no repeated pair query needs exactly **τ+e+4** reads for **15≤e≤23** flagged erasures. At address 127 the exact budgets are **83 through 91**. This extends [Weil's exact ladder through 14](./gilbreath-inverse-pascal-adaptive-erasure-square-thresholds.md). The 24-erasure rung is not asserted.

## Lower bound and conventions

Use the final-two-component adversary in the preceding proof. With at most three nonproductive successes, the last two odd components have sizes summing to at most eight, and their cross menu has size at most 5·3=15. Hence e≥15 forces four nonproductive successes, in addition to τ productive successes and e erasures.

For the upper bound keep trying unmatched singleton pairs. No stall occurs at ≥8 singletons, since 28>23. Only stalls at 6 or 4, or a final pair, need attention. A *grow* attaches an untouched successful pair to a specified odd component, using one nonproductive success. The pool is large: even after all planned grows, ≥τ−10 old pairs are available, giving more than 23 incidences from any specified site. Any erased attachments stay charged to the same global erasure budget. Except when explicitly using the new pair's fresh cross routes, arguments below count all physical cross edges and may include already-erased ones; no success can have crossed a boundary between still-distinct components.

## Two singleton odds

Use the ordinary exhausted-menu strategy on the final two components. Grow the smaller only when all cross edges have been erased. The menu sizes are 1, 3, 9, 15, 25, so four grows suffice.

## Four singleton odds: six erasures already

Call the originals x,y,z,w. Grow x with old pair P. Try to join that triple to another singleton; there are six routes via P.

* **One succeeds**, say with y. The even component E={x,y}∪P is size four. Try z or w to E. The original-to-original edges were already erased, so each has two new edges through P. If one succeeds, say z, grow w twice if necessary. Now sizes 5 and 5 are enough. Total nonproductive successes: at most four.
* **Both singleton-to-E menus fail.** At least 10 erasures are already spent. Grow z with Q and try to attach its triple to E: the eight Q-to-E edges are available apart from erasures. If one succeeds, the odd component has size seven. Grow w once more, giving size 7 versus 3. The 21 cross edges cannot all be erased: among the already erased original edges, at least three are internal to the larger component, and the two z-to-P edges are also internal. That gives 21+5>23. If the eight Q-to-E edges all fail instead, at least 18 erasures are spent. Grow w with another pair and use a cross edge of the two triples. Their old singleton edge was erased, but the other eight links cannot all have been lost on the remaining five. The two original members and P are already even.
* **None of the six initial P-to-other-singleton routes works.** At least 12 erasures are spent. Grow y with Q. Try all edges between the triples of x and y. Six of these were not among the twelve forced erasures: x-to-Q (two), P-to-Q (four). If this succeeds, the even component E={x,y}∪P∪Q has size six. Try its edges to z,w; only the four links through Q are not known erased. If one succeeds, grow the remaining singleton and finish with sizes 7 and 3. At least seven erased edges are internal to the larger component: three original edges and the four P-edges to two originals. This makes 21+7>23. If all four links through Q fail, ≥16 erasures are spent. Grow z and w separately with fresh pairs. The eight nonoriginal links between them cannot all fail with ≤7 erasures left.
* **The two grown triples in the preceding bullet cannot join.** Now ≥18 erasures are spent. Try the four Q-edges from y's triple to z or w. If one succeeds, say with z, grow w. Its new pair supplies six edges into x's odd triple. If they all fail, ≥24 erasures have been spent, already impossible here. If both Q-to-singleton menus fail instead, ≥22 erasures are spent. Grow z and w with distinct fresh pairs. Match x's triple with z's and y's with w's; each has six edges from the new pair to the older triple, so the at-most-one remaining erasure cannot block either.

## Six singleton odds: fifteen erasures already

Grow one singleton with P. Ten P-edges to the other five singleton sites are available apart from erasures, so one succeeds, making an even four-site E. With four other singletons left, try the eight edges from P to that shore. If all fail, 23 erasures were spent; grow any two of the four singles with different matched pairs and productively match each grown triple with one remaining singleton. This uses three nonproductive successes in total.

Otherwise a third original attaches to E, making an odd component of size five. Try the six P-edges to the three remaining originals. If all fail, at least 21 erasures are spent. Grow two of these three singleton odds with fresh pairs, using the third and fourth nonproductive successes. The ungrown singleton has four possible routes to the two fresh pairs, so can join one triple. The other triple can join the five-site component via its ten fresh-pair cross edges. At most two erasures remained, so both joins work.

If a fourth original does attach instead, E is even of size six. Try to attach one of the two remaining originals through P. If all four of those edges fail, at least 19 erasures are spent; grow both with separate pairs (nonproductive successes three and four). Their eight nonoriginal cross edges cannot all be erased with at most four erasures left. If one attaches, grow the other with a fresh pair and get sizes 7 and 3. At least ten of the fifteen original erasures are now internal to the larger component, so 21 cross edges cannot all fail.

The counting model concerns the full lane of flagged-erasure parity reads. It neither assumes these erased states occur in prime data nor proves the unsigned Gilbreath integer wall.
