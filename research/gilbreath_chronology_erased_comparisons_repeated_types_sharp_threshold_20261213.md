# Erased comparisons: sharp obstruction length with repeated hot types

The [distinct-type bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ef681841ac5f8117d5ec18b1756ed64150f1635a) asks how many erased edges allow a shortest directed cycle of length l≥5. With **stable same-type comparisons retained**, and arbitrary erasures of intertype dependent comparisons, the sharp thresholds allowing any multiplicities are
```
l                 5  6  7     l≥8
minimum erasures  1  3  5     (l²−7l+8)/2.
```
The five-cycle already needs just one erasure even with distinct types: on consecutive labels 0,…,4 use 0→2→4→1→3→0, and erase the sole remaining comparison 0–4. This is also the step-two construction in the distinct-type note; its phrase “two” is a loose sufficient number, not the threshold from its own formula.

## Bound for repeated types

A shortest directed cycle is chordless. All copies of one type are comparable by the retained stable order, so a type can occur at most twice in that cycle, and when doubled its two occurrences must be consecutive. Compress them to a block. This gives a cyclic type order with distinct block types; consecutive blocks must not be consecutive amplitudes.

Let a_i=1 or 2 be the multiplicities of those block types, sorted by amplitude. If successive sorted amplitudes differ by one, they account for a_i a_(i+1) intrinsically absent comparisons, all chords. Otherwise that pair contributes zero. Let W be the sum of these products. For three or more distinct types, W≤2l−4: include every adjacent term for an upper estimate, use a_i a_(i+1)≤a_i+a_(i+1), and subtract the slack of one for each singleton endpoint of the sorted line, in its different adjacent edge. The sum of the unadjusted bounds is 2l−a_first−a_last. Each missing comparison besides those W must instead be erased, so the required number is at least l(l−3)/2−W.

For l≥8, take d=max(5,ceil(l/2)) consecutive amplitudes, double the internal types and choose the endpoints singleton or doubled to produce l names. This yields W=2l−4. Order the type blocks cyclically by the even indices then odd indices (0-based, increasing within each list), which uses no consecutive-amplitude block transition for d≥5. Within each block use stable order. Erase all remaining chords and orient the cycle. The data are compatible within each surviving dependent pair projection: for each neighboring block pair in the cycle its one required intertype edge can be extended to a full pair interleaving, independently of other pairs. The observed directed cycle is then the only directed simple cycle.

For l=5,6,7 the exact maxima of W are 4,6,9. Three types allow no intrinsically missing edge, since the type cycle uses all three pairs. With four types their missing pairs must form a matching (any two missing edges meeting leave that type with degree at most one), giving maxima at most 3,5,6 for the respective l. With five or more types, start with at most d−1 absent comparisons at multiplicity one. An interior doubling adds at most two and two adjacent doublings can add one extra jointly. This gives the stated upper bounds, and five consecutive types with multiplicities (1,1,1,1,1), (1,2,1,1,1), and (1,2,2,1,1) attain them with the even–odd cyclic block order.

Exact enumeration checked the maximum for every l=5,…,10 by listing sorted 1/2 multiplicities, marking adjacent-type gaps as consecutive or not, and seeking a Hamilton cycle in the remaining type comparisons. This is a result about partial comparison diagrams, not physical erasures or orders on primes. If same-type stable comparisons may themselves be erased, the bound no longer applies.
