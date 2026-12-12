# All active block compositions at moment degrees seven and eight

2026-12-12. **PROVED/FINITE-EXACT in the integer marked-moment chart.** Apply the [ideal-seed bridge theorem](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) to two classical ideal Prouhet–Tarry–Escott pairs. Thus every active block composition is realized through degree seven (64 compositions) and through degree eight (128 compositions). This allows seven unresolved pairs at degree seven without the spacing-independent binomial recipe; it does not rebut the narrower obstruction to that recipe, require equally spaced pair centers, or authorize arbitrary common singleton padding at the bridged seams.

The classical seeds are recorded in the introduction of [Caley and Martínez-Moro, *Newton polygons and the Prouhet–Tarry–Escott problem*](https://www.sciencedirect.com/science/article/pii/S0022314X16302918).

| degree | ideal seed A | ideal seed B | common bridge entries | first unequal moment A−B |
|---|---|---|---|---|
| 7 | ±{5,14,23,24} | ±{2,16,21,25} | −22, −15, −4, 4, 15, 22 | p8: −9686476800 |
| 8 | 1,25,31,84,87,134,158,182,198 | 2,18,42,66,113,116,169,175,199 | 19, 37, 71, 100, 129, 163, 181 | p9: −30396825300441600 |

Tarry provided the degree-seven seed; Létac provided the degree-eight one. Sort both lists in each seed. At any desired interior active boundary insert its listed bridge into *both* rows, leave it out if the adjacent pairs are merged. If selected boundaries correspond to a composition c_1+...+c_h=d, the resulting block lengths are c_i+1. Matched powers stay matched under adding common coordinates; block sums match by the bridge formula from the cited theorem. Positivity is obtained by a common integral translation (e.g. +26 at degree seven), preserving every displayed moment difference through the first visible degree. All parts in a profile are distinct.

A finite direct replay iterated every bridge subset for both seeds (192 cases), sorted each row, checked strictly increasing order, matched both rows' individual block sums and each power sum through d, and confirmed the respective 64 and 128 distinct resulting compositions. This is a construction in the multipartite observer bank, not a new Prouhet–Tarry–Escott seed or an unconditional extremal-graph consequence.
