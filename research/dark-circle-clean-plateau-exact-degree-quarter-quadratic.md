# Clean plateau to nearly t²/4 erasures by exact fresh degree realization

For t≥300 and t+3≤e≤t²/4−2t in the sufficiently large high-girth regular first bank, the exact worst clean finishing batch is **e(t+1)**. Every erased matching attains it. This extends [Euler's t²/10 range](https://github.com/eliottcassidy2000/math/blob/85f314f40fb0b7b5b3c441704e42f649836466ab/research/dark-circle-clean-plateau-one-deficient-shore-quadratic.md) without paying a separate bipartition deficit in the read graph.

Assume e>t²/10 and there is a nonsingleton candidate; otherwise use the previous result or the [general singleton-only proof](./dark-circle-clean-erasure-plateau-uniform-to-first-triple.md). Let R be the largest smaller shore of a plausible flip, m the number of varying sites, N the varying nonendpoints of the erased forest, and a_v the erased degree. The earlier forest bounds give R≤(t+e−2)/(t−1)≤t/4; at most 2e−(t−2)(R−1) erased endpoints; and each varying nonendpoint a live neighbor of some site in the heavy set H of erased degree ≥t+4−2R. Count heavy incidences using their forest, as Euler did:
```
|H| ≤ e/(t+3−2R),   N≤(2R−3)|H|.
```

## Shrink the requested degree and realize it on actual fresh pairs

Request degree d_v=t+1+a_v+1_{a_v=0} at v. A one-site difference needs at most t+a_v, by the [live-cut XOR identity](./dark-circle-clean-erasure-plateau-quadratic-range.md). At every site the proposed degree is at least t+2. Hence every difference of size 2≤h≤2R≤t/2 gives comparison distance at least h(t+2)−h(h−1)≥2t+1. The degrees suffice.

We can realize them entirely using fresh internal pairs, with only a parity adjustment: if the total is odd, add one incidence to any site. Write D for the even sum and Δ≤2t+3 for the maximum. This degree sequence is graphical: for an Erdős–Gallai index h≤Δ the same estimate as the [uniform switch proof](./dark-circle-clean-erasures-uniform-star-through-e-plus-one.md) works when D≥Δ(Δ+1); above Δ the h(h−1) term suffices. Here m≥e+1 (the e erased edges form a forest), so D≥(e+1)(t+1). Choose a realization using as few forbidden bank edges as possible. A forbidden edge xy can be switched using a directed realization edge uv with u avoiding x,y and the realization and bank neighbors of x, similarly for v at y. At most 2(2+Δ+(t+1))Δ≤12t²+42t+36 directed reads are excluded; D is larger when t≥300 and e>t²/10. This improves the realization unless no forbidden edge remains. Thus the cost is exactly half the requested sum, rounded up, with no external-read premium.

## The compression covers all extra incidences

Let d=t+1. Because m≤2e−(t−2)(R−1)+N, the cost is at most
```
ed+e+1/2 − (d/2) · [(t−2)(R−1)−(1+1/d)N].
```
The bracket is at least t/2:
- If R=2, |H|≤e/(t−1)≤t/4. The bracket is at least t−2−(1+1/d)t/4≥t/2.
- If R≥3, |H|≤(t²/4−2t)/(t/2+3)≤t/2−6; hence (1+1/d)|H|≤t/2−11/2. The resulting lower bound (t−2)(R−1)−(2R−3)(t/2−11/2) increases with R, and already exceeds t/2 at R=3.

Therefore every nonsingleton ledger costs at most ed+e+1/2−t(t+1)/4<ed. The erased matching attains ed as before. This is still a clean-transcript theorem and does not rule on larger e.

## Archive connections

- [Expanded tournament-matrix dictionary](../04-computation/tournament_matrix_expansion_atlas_codex_s212.py) distinguishes a matrix identity from an actual tournament-facing interpretation. Here the requested degree vector is realized by an actual fresh-edge matrix, not by permitting repeated labels.
- [Integral Roth root-gate extremizers](./roth-integral-euler-mark-root-gate-binomial-extremizers.md) separate exact marked correction from a larger everywhere-polynomial report. Here the one exceptional degree increment applies only to nonendpoints, rather than paying an extra incidence at every erased endpoint.
- [Mixed Mondrian repair via Steiner blocks](./ramanujan-mondrian-mixed-planar-odd-repair-even-steiner-partition.md) replaces independent defect repairs by a single geometry-respecting construction. Here a degree-preserving switch likewise respects the old bank while eliminating a globally charged deficit.
