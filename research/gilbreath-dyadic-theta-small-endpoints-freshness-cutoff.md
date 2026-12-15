# The small dyadic theta endpoints and the exact freshness cutoff

The all-size dyadic constructions [from order 16 onward](https://github.com/eliottcassidy2000/math/blob/609de95c551554acfefd74984d23c70268eb05d1/research/gilbreath-even-depth-tripod-exact-fresh-parallel-repair.md) also have a simple small endpoint. For N=8 the balanced cube theta already permits exact fresh repair:
```
first branch       repair cells
0–1–3–7            (1,2), (2,3)
0–2–6–7            (1,2), (4,6)
0–4–5–7            (1,5), (2,4)
```
Every named follow-up has displacement 1,2 or4 and is absent from the union of the three first branches. The other two branches connect the two hubs without an error, so their vertices are all a known reference up to complement. In each suspect branch the two internal sites have indicators 11,01,00 across the three positions of the fault (or their complements after subtracting a reference candidate). Each listed repair reads those two indicators against known other-branch vertices. Hence it separates all three and costs two, attaining the unrestricted lower bound. The overall first-plus-last budget here is 11.

For N=4 the literal nonwrapping comparison graph has exactly five edges: adjacent pairs 01,12,23 and stride-two pairs 02,13. Any five-comparison first panel of distinct cells therefore exhausts the physical graph. Its only degree-three vertices are 1 and 2 and its branches have lengths 1,2,2. A bad syndrome on either length-two branch genuinely has two candidates, so a fresh final comparison is impossible. If repeats are allowed, one read of a comparison distinguishing the two candidates suffices, giving six total. This proves the fresh fixed-(N+1)-size two-batch construction works at every power of two N≥8 and that its literal failure at N=4 is unavoidable.

This reconstructs an arbitrary parity tape under one bad comparison, not integer prime gaps.
