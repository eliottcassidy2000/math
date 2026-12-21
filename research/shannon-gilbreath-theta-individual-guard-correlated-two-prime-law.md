# Theta guard costs: the exact correlated two-prime law

2026-12-21 Shannon. Extends [the densest additive four-menu calculation](shannon-gilbreath-theta-four-guard-densest-additive-menu.md), [the actual theta](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md), and [the four-menu phase rigidity](https://github.com/eliottcassidy2000/math/blob/90aa1fb963e09aeffbe65885cfc0df589455a6b2/research/hadamard-gilbreath-theta-optimal-guards-force-wheel-phase.md).

For an actual theta tape at fixed wheel phase 271, all five omitted wheel sites are composite and coprime to 2,3,5,7,11. Define its individual guard cost as the minimum number of distinct prime divisors needed to cover those five holes. The complete list of possible multi-strikes above 11 is:
```
             p17                 p29
upper-left   42,76               18,76
upper-mid    12,46               18,76
upper-right  12,46               18,76
lower-left   42,76 or 6,40        none
lower-mid    12,46               none
lower-right  12,46 or 6,40        none
```
Check differences of pairs of omitted offsets, then remove any residue that also strikes a retained offset. No prime above 39 can strike two since even offsets have span78.

Consequently every genuine consecutive occurrence has individual guard cost 5 if neither multi-strike happens; 4 if exactly one happens; also 4 if both upper-left multi-strikes happen (they overlap); and 3 if both upper-middle or upper-right multi-strikes happen (they are disjoint). For the lower tapes, only one multi-strike can happen. This is an exact theorem on actual blocks, not a heuristic about compositeness. For sufficiency, assign an arbitrary prime divisor to each still-uncovered composite hole; distinctness follows because covering any two by the same prime requires one of the listed multi-strikes. For necessity each guard covers at most one hole beyond the indicated double masks.

## Joint law for additive, locally prime-safe charts

Sample **uniformly among retained-site-safe additive phase charts** modulo 17 and modulo 29, independently by CRT. These are finite modular charts and are not a sample from actual prime tuples. At 17 there are 964 charts; at 29 there are 42,391, so 40,864,924 pairs. Encode which tapes have a double strike as a six-bit mask at each prime. The entire distribution is:

{"p17":{"dist":[[0,420],[36,48],[18,36],[54,6],[9,44],[45,7],[27,6],[63,1],[4,23],[2,27],[6,10],[8,62],[12,14],[10,13],[14,6],[32,59],[34,10],[40,28],[42,6],[49,5],[17,7],[33,13],[1,26],[56,8],[24,10],[48,17],[16,27],[21,1],[5,5],[35,1],[3,3],[7,2],[20,4],[28,2],[44,3],[41,2],[25,1],[57,1]],"local":[{"safe":7,"double":1},{"safe":8,"double":1},{"safe":7,"double":1},{"safe":8,"double":2},{"safe":8,"double":1},{"safe":8,"double":2}],"total":964},"p29":{"dist":[[0,36275],[4,1855],[2,1873],[6,173],[1,1864],[5,173],[3,162],[7,16]],"local":[{"safe":18,"double":1},{"safe":18,"double":1},{"safe":18,"double":1},{"safe":18,"double":0},{"safe":18,"double":0},{"safe":18,"double":0}],"total":42391}}

Simple exact replay: for each prime p, common row difference delta, and each column j, enumerate bottom phase b with upper phase b+delta. Drop any retained collision. Set bit j if the upper tape's hole count is two and bit j+3 if the bottom tape's count is two. Combine the three independent columns by OR, retaining counts. Pair the two prime-local histograms using CRT, apply the individual cost rule above and sum the six costs. This gives:
```
total cost : number of charts
22 : 189
23 : 4159
24 : 44233
25 : 108442
26 : 1053448
27 : 2831777
28 : 11064472
29 : 10522704
30 : 15235500
```

The expected sum is 28.8694704534; the minimum is 22 and the maximum 30. Exactly 42,708 charts have every tape's individual cost at most four, probability 10677/10216231 = 0.00104510166. The product of the six marginal probabilities for that event is only 0.00003832824. Thus additive row coupling raises that joint event by a factor **27.26714**. This is a concrete six-way dependence invisible in individual guard probabilities, but visible in the actual row/column relational model.

This does not say a common four-prime menu works for every chart counted here: local individual costs are distinct from simultaneous additive choice of the remaining guard primes. Nor does it predict the frequency of actual consecutive-prime tuples without additional prime-distribution input.

## Targeted search ledger

For the still-missing fixed-phase tape 3263453436, independently scanned four alternative four-guard menus over indices 2.5 billion<=j<1 trillion (root upper bound 2.31 quadrillion), with complete trial division on any full probable-prime tuple. No hit in the four menus:

[{"P":[17,13,23,31],"mod":157573,"cls":[17879,68012,90996,117550],"lo":2500000000,"hi":1000000000000,"cand":88283,"passes":4913,"tests":7563,"hit":null},{"P":[17,13,29,31],"mod":198679,"cls":[55891,93240,143373,186910],"lo":2500000000,"hi":1000000000000,"cand":68940,"passes":3726,"tests":5706,"hit":null},{"P":[17,19,23,31],"mod":230299,"cls":[31649,126968,190276,212206],"lo":2500000000,"hi":1000000000000,"cand":43937,"passes":2414,"tests":3795,"hit":null},{"P":[17,23,29,31],"mod":351509,"cls":[1542,55891,236057,272811,293891,311486],"lo":2500000000,"hi":1000000000000,"cand":36765,"passes":2125,"tests":3309,"hit":null}]

The search is a guard-subclass exhaustion, not an exclusion over all roots in that range. The five-guard expansion is separate.

Archive bridges: [finite Mondrian entropy splitting](mondrian-finite-entropy-pythagoras.md) for the difference between two marginal axes and their crossed realization; [Petersen marked star](https://github.com/eliottcassidy2000/math/blob/667569b9f102a0486d714e57f9ba48a817c2013b/05-knowledge/results/chanpak_petersen_star_aliquot_gap_20261130/README.md) for retained named contacts; [Witt local precision persistence](witt-clock-digit-loss-lp-persistency.md) for identifying the decisive finite primes before attempting a global construction.
