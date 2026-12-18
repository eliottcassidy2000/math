# The named reserve has a pentagon–long-cycle decoder

In the [named 31-site reserve](./tournament-31-physical-reserve-translation-only.md), fix a clock c with step multiplier d_c∈{1,3,5}. Make a graph whose 155 vertices are its named physical pairs (layer i, oriented start s), for the step d_c·2^i on Z/31. Every named mixed triangle with two edges of clock c becomes a graph edge joining those two majority-pair vertices. This graph is **31 separate pentagons** for multiplier 1 and **one 155-cycle** for each of multipliers 3 and 5. In particular fixing a clock's progression packing and incoming singleton ports leaves **at most one** outgoing mixed matching, with a linear-time existence test. This is a physical decoder, not an exclusion of one of the six remaining 137 profiles.

## Voltage and independent parity checks

The following rows give the order of the five layers and the corresponding increments of the physical oriented-start coordinate s. These are obtained from the 15 named representatives in the [saturated-clock replay](./shannon-named-steiner-137-saturated-clock-excluded.md), using just the five representatives per majority clock. Translating a triangle translates both named starts, so the increments do not change.

|Multiplier|Layer order (cyclic)|Start increments mod 31|Voltage|
|---|---|---|---|
|1|0,3,1,4,2|24,6,17,12,3|0|
|3|0,2,4,1,3|22,0,11,0,0|2|
|5|0,2,4,1,3|0,2,0,0,0|2|

At each pair vertex there are exactly two such outgoing candidates. Therefore this finite list gives a complete cyclic advance. One lap advances the start by the voltage; voltage zero gives 31 copies of the base pentagon and voltage two has order 31, giving a single 155-cycle. This is the same distinction between a projected cyclic order and its full physical transport as in the [Mersenne cyclic order](./tournament-31-physical-reserve-translation-only.md), but for two majority edges, not for homogeneous progression blocks.

For clock 1 label a pentagon by j=s−o_i with (o_0,o_1,o_2,o_3,o_4)=(0,30,28,24,16). A homogeneous progression based on (i,s) uses pair vertices (i,s),(i,s+2^i),(i+1,s); its pentagon labels are j,j+2^i,j+2^i since o_i−o_(i+1)=2^i mod 31. Let U_j count incoming singleton ports with label j, P_(i,j) count homogeneous blocks based at (i,s=j+o_i), P_j=Σ_i P_(i,j), and M_j count outgoing mixed blocks whose two majority vertices lie on pentagon j. Then every physical fill obeys the 31 exact equations
```
U_j + P_j + 2 Σ_i P_(i,j−2^i) + 2M_j = 5,
U_j + P_j = 1 mod 2.
```
These are positional constraints, not just the global mod-33 or mod-11 charges. In particular at most two outgoing mixed blocks can occupy one pentagon, and one can reject partial searches where the available progression bases and incoming singleton ports cannot repair a parity at a named pentagon.

## The forced matching and the remaining search

Delete all pair vertices covered by the given homogeneous progression packing or by the prescribed incoming ports. The uncovered pair vertices must be matched by mixed outgoing triangles. Each remaining component is a path or an entire odd cycle. An entire odd cycle or any odd-length run (number of vertices odd) rejects the input. Each even path has exactly one perfect matching, by forcing the edge incident to its endpoint and iterating. Thus all legitimate outgoing choices are uniquely decoded. A one-edge-degree test alone would miss a 3-vertex path: both ends see an available edge but cannot use both.

For the cyclic labels A=XXY, B=YYZ, C=ZZX, fixing the named A bank and the homogeneous progression packings in X,Y suffices to determine an entire candidate system. In X the uncovered pairs after subtracting A and the X packing must be the singleton ports of C, each of which has a unique named mixed triangle. In Y subtract the singleton ports forced by A and the Y progression packing, and decode B via even paths. Finally all holes in Z are named: apply the [unique signed progression inverse](./tournament-31-port-boundary-exact-signed-progression-fill.md) and require binary coefficients. Check all collisions. This transfers the [saturated rainbow patch](./shannon-named-steiner-137-saturated-clock-excluded.md) to arbitrary deficits while eliminating the entire branching over B for a fixed Y packing.

Three archive readings keep the roles distinct: the [cyclic 31-site reserve](./tournament-31-physical-reserve-translation-only.md) names each physical pair, the [pair displacement closure](./riemann-named-31-reserve-143-pair-displacement-filter.md) sees parity only after projecting to steps, and the [progression-layer inverse](./tournament-31-port-boundary-exact-signed-progression-fill.md) forces the final binary state in a different clock. The new matching decoder uses incoming ports at their actual coordinates, not their residue inventory.
## Physical footprint correction begins at five mixed blocks

On an odd cycle a set of endpoints determines a matching uniquely if it determines one at all. Thus for exactly k outgoing mixed blocks there are precisely [x^k](1+5x+5x²)^31 admissible pair footprints in the short-pentagon clock, and [x^k]P_155(x) in either long clock, where
```
P_n(x)=r_+^n+r_-^n,   r_+ + r_- = 1,  r_+ r_- = −x.
```
This is the cycle matching polynomial (trace of the two-state transfer), with P_0=2 and P_5=1+5x+5x². The counts ignore incoming ports and progression geometry; unlike raw port inventories, they count actual marked footprints in one clock. The long and short clock counts are identical through four mixed blocks. At five, the long clock first leads, by exactly 31. In fact
```
P_155(x) − P_5(x)^31 = x^5 Σ_(j=1)^30 P_5(x)^(30−j) P_(5(j−1))(x).
```
The identity follows by iterating P_(5(j+1))=P_5 P_(5j)+x^5 P_(5(j−1)), the plus sign coming from the odd length 5. In particular the comparison is coefficientwise and the first difference is 2+29=31. At k=13, the two exact masses are 949714747951171875 and 949796750230536075, about four in a trillion of all 26-pair subsets of a clock. Do not treat that fraction as the rejection rate of actual progression leaves, whose distribution is not uniform. This is a physical counterpart to [Euler's 11-periodic inventory correction](./tournament-31-mixed-port-raw-inventory-quasipolynomial.md), not the same count.

## Archive draws: three different failure modes

- The [Ferrers sentinel Gram determinant](https://github.com/eliottcassidy2000/math/blob/2bc66772ca26695647d9de1cb47338f334190c37/research/pollock-sentinel-cycle-polynomial-positive-min-kernel.md) gives negative real roots by a positive Gram matrix. Here the same sign follows from the two-state recurrence, with exact roots −1/[4 cos²((2j−1)π/(2L))], 1≤j≤floor(L/2). At L=155 each of the two L=5 roots survives, once rather than 31 times (the odd index multiplies by 31). Thus the projected footprints and full transport agree in the first four moments but already have different spectral support. This is not an identification of their Gram kernels.
- The [Ramanujan–Nagell two-lie sphere](https://github.com/eliottcassidy2000/math/blob/bdd458e42330aa97554ba2b67037f43faed5fbb4/05-knowledge/results/hadamard_crt_subcube_two_liars_imperfect_sphere_at_78_20261212.md) separates volume from a feasible physical query. Here the first discrepancy of 31 is likewise an exact volume difference, not a count of repairs compatible with the progression packing.
- The [quartic intercept fault budget](https://github.com/eliottcassidy2000/math/blob/c9e8eef19c0b69e294add998edb8cd97017ea031/research/gilbreath-quartic-intercept-fixed-fault-budget.md) gets a sum of 8 lower bounds from disjoint owner classes. The 31 disjoint pentagons make the same additive counting move legitimate for the consistency checks; the step-3 and step-5 clocks have only one component, so treating their five-layer projection as 31 independent checks is false.
