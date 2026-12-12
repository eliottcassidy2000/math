# Ordinary median carriers with optimal leading order \(2h+O(\log h)\)

2026-12-12. The [ternary marker compiler](https://github.com/eliottcassidy2000/math/commit/cca91a69d8dace6e40fe0d7fb06aea610cea0385) used a neutral color to recognize its marker. In ordinary tournaments, the marker can instead be made the **unique embedding of a random logarithmic tournament**. For every finite median graph with \(h\) hyperplanes this yields a rigid ordinary tournament on \(2h+O(\log(h+2))\) vertices whose exact single-vertex parent-copy graph is the given median graph. The leading constant 2 is optimal in the distinct-role model with one extra per hyperplane. It does not use the clean-card hypothesis, so [bounds on that hypothesis](https://app.slack.com/archives/C0CR5PHT4LR/p1797036805364709) are not contradicted.

## Construction and probability bound

Prepare \(h\) original roles and \(h\) extras, with all their mutual contacts fixed by [Gauss's two-bit compiler](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14). There are no other constraints on this portion. Adjoin \(m\) named sentinel vertices. Draw all sentinel-sentinel arcs independently fair. For each role pair, draw an independent fair \(m\)-bit address and use it as the contacts of both vertices to the \(m\) sentinels. Role-address collisions have probability at most \(\binom h2 2^{-m}\).

Let \(F\) be the sentinel tournament. Fix an injection \(f\) of its \(m\) vertices into the upper tournament, and let \(r\) be the number of moved sentinel labels. If \(f\) is an embedding, each original sentinel arc equals its image arc in the corresponding direction. At least \(r(m-2)/2\) of these comparisons are nonloop: an unordered pair fixed by the injection has both endpoints fixed or is a 2-cycle of sentinel labels, so the count follows by subtracting \(\binom{m-r}{2}+r/2\) from \(\binom m2\).

Condition on every address and all mutual role contacts. The only random variables left are the independent sentinel-sentinel arcs. Each comparison equates a source arc to a possibly complemented sentinel arc or to a fixed value from outside the sentinel tournament. Each sentinel arc is a source at most once. Thus the nonloop comparison graph has one outgoing arrow per source at most, with fixed values regarded as sinks. Internal cycles can use up at most half their equations as dependencies (length at least two); tree comparisons give one independent restriction each. Equivalently, in each component with a fixed-value sink solve along the oriented trees, and in each component ending in a directed cycle choose one free bit on the cycle unless the signs are inconsistent. Therefore the probability of this partial isomorphism is at most \(2^{-r(m-2)/4}\). This bound is uniform in the conditioned addresses, including the repeated addresses across role pairs.

The number of injections moving \(r\) is at most \(m^r(2h+m)^r\). A union bound rules out all nonidentity embeddings of \(F\) if
\[
 \sum_{r\ge1}\left[m(2h+m)2^{-(m-2)/4}\right]^r
 +\binom h2 2^{-m}<1 .
\]
For example \(m=\lceil16\log_2(h+2)\rceil+32\) suffices. This argument certifies existence simultaneously for the specified compiled role graph, whatever its mutual arcs.

## Exact parent-copy and automorphism readouts

Take the old roles plus the entire sentinel set as the parent. Every parent copy's restriction to the sentinels is an embedding of \(F\), so all sentinels are present and fixed pointwise. The distinct addresses then force each role to one of its two vertices. The two-bit compatibility table characterizes exactly the desired vertices of the median graph; one change of role means one change of vertex. For upper automorphisms, the same unique embedding fixes the marker, the distinct addresses fix each pair as a set, and the internal directed arc fixes the two ends individually. Hence the upper tournament is rigid.

The argument replaces robustness under all deletions by uniqueness of one rigid marker. It works even though the twin-address portion is deliberately allowed to have highly repetitive deletion cards.
