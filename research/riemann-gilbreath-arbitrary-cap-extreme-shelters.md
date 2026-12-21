# At every integer cap, extreme drivers have exact binary shelters

Let C≥2 and let x be an open row with all entries in [0,C]. Let x^(t) be its adjacent absolute-difference evolution, and let h_i=[x_i=C]. Then at every cell
```
[x^(t)_i=C] = [x_i,…,x_(i+t) all lie in {0,C}] · (D^t h)_i ,
```
where D is binary difference. In particular even one strict interior entry in that cell’s initial ancestry permanently rules out the *maximum* C at that cell. This generalizes the [ternary high-bit Ferrers shelters](https://github.com/eliottcassidy2000/math/blob/943d7217eb67228434d472f0d6c94a40dca5943b/research/riemann-gilbreath-ternary-relay-ferrers-shelter-rank.md); it concerns only the maximum, not all intermediate digits.

For necessity induct on t, working in the shortest ancestral slice. A maximum C in the final comparison has one parent C and the other 0, since no cell can exceed C. The initial slice for the parent C consists entirely of extrema by induction. Thus all initial entries except the one new outside entry are extrema. If that outside entry u were strict (0<u<C), it would have a single boundary path in the neighboring parent cone. Along this path each other input is a difference of an all-extreme slice, so is either 0 or C. The value therefore stays in {u,C−u}, bound away from zero, contradicting that the neighboring parent is 0. This uses exactly the [one-marked-boundary reflection](https://github.com/eliottcassidy2000/abstract-structures/blob/ff1c53ea45409c49163e37156e5daeeca5c413c0/abstract-concepts/gilbreath-one-marked-boundary-exact-two-state-driver-compiler.md). Conversely an all-extreme window reduces after division by C to ordinary open binary difference.

Consequences:
* In a fixed extremal/nonextremal mask with maximal extreme-run lengths L_i, the row-t map on the free extreme labels has rank Σ max(0,L_i−t); every surviving pattern is attained. The maximum indicator's geometry is independent of the numerical values of all strict entries.
* On a right-edge collar at a verified local cap C, the first strict entry encountered from the right drops the maximum to C−1 for every later driver whose ancestry stays in that slice. This does not require an all-extreme run to actually attain C.
* At C=3 one has a useful moving reset: after the longest all-extreme run in a capped slice is shorter than the current comparison depth plus one, the surviving subrow is certified to cap two without measuring its integer comparisons. The cap-two [two-count collar](https://github.com/eliottcassidy2000/math/blob/3dff97cde0ca9a6c6e260d59512e6147128fb753/research/riemann-gilbreath-ternary-island-two-count-collar.md) then applies wherever that subrow has the requisite marker. One cannot infer the new ternary mask from the old extreme mask alone.

This result is conditional on an integer cap on the complete ancestral slice. It does not assert a fixed-depth cap for prime gaps.

Exhaustive replay: 4,366,150 cells at caps 2–6 and widths 1–6.
