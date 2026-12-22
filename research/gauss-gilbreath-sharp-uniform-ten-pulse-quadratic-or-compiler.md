# Sharp uniform ten-pulse compiler for quadratic Gilbreath OR moments

2026-12-22. Work with the necessary unsigned mod-3 residue model: binary pulse word f on {0,...,2^k−1}, h=Zf its subset-zeta image, and h avoids interior 010. The quadratic moment syndrome of two prescribed distinct pulses x,y fixes h at sites missing at most two bits. This is not a guarantee about the actual height or sign of differences of consecutive-prime gaps.

**Theorem.** For EVERY k and feasible quadratic two-pulse syndrome, there is a valid completion of weight at most **10**. The bound is sharp: Euclid's [32-slot pair (1,17)](https://github.com/eliottcassidy2000/math/blob/64b339f062c538cfd6f33120165006c64f5b542b/research/euclid-gilbreath-or-two-pulse-second-weight-obstruction.md) requires ten. In particular every feasible minimum is one of 2,6,8,10 (a nonzero correction with zero moments has minimum weight eight, so weight four is impossible; the constant moment enforces even weight). The theorem closes the all-scale upper bound, not the per-pair exact minimum beyond the known finite spectra and Weil's aligned-block lift.

## 1. A bounded carrier with an exact physical seam closure

Use [Heraclitus's high-type duplication and 65 templates](https://github.com/eliottcassidy2000/math/blob/4d87940607bd446a51f4ce243e94cece4105388f/research/heraclitus-gilbreath-quadratic-or-uniform-sixteen-pulse-type-seam-compiler.md), retaining the lowest three individual coordinates and compressing each higher pair-of-address-bits type (10,01,11,00) to a single repeated coordinate. On lifting f the support size does not grow; a quadratic polynomial restricts to a quadratic polynomial, so the moments are exact. In the physical h image, a high block reads the compressed h at the AND of the physical bits belonging to each type. This is why the full seam graph, not just the multiset of types, must survive.

The 65 universal seam templates are not merely loose conservative supersets: they are exactly the **maximal realizable high-counter seam graphs**. To see it, use a mask S of present high types, absent types omitted rather than encoded as fixed ones. Let E be the set of directed adjacent AND masks of the binary counter. Append one type t as a new most significant coordinate:

- Already present t: E' = E ∪ {(a\t,b\t):(a,b)∈E} ∪ {(S\t,0)}; S unchanged.
- New t: E' = E ∪ {(a∪t,b∪t):(a,b)∈E} ∪ {(S,t)}; S←S∪t.

For the first half the new high bit is zero, for the second half it is one, and the old terminal and initial masks are S and 0. Hence both equations are exact, including the physical join. The finite automaton starting (∅,∅), closed under the four append types, has 7,281 distinct states and exactly 65 maximal graphs at fixed S. Each agrees exactly with Heraclitus's graph for its word's order of first appearance; all maxima have generating words of length ≤11. Explicitly the maximal order (1,2,3,4) can be attained by [1,2,1,3,1,2,4,1,2,3,4], and permuting / truncating the type construction realizes the smaller orders. Exhaustive closure and inclusion comparison are in the replay. Thus this particular compression's universal physical seam test does not lose information just through gratuitous additional edges.

## 2. Combine local h-coordinate repair and affine f-flat moves

Heraclitus's deterministic h-cell cleanup and local weight reduction already returned these valid witness counts:
```
weight:  2   6   8   10   12  14  16
count:1006 243  60  506  136 130  24
```
There are 2,105 cases and 290 with weight >10. Do not vary the pins, or weaken the universal seam graph, to improve those cases. Instead move on the ORIGINAL pulse support: XOR with an affine binary 3-flat F inside the compressed coordinate cube. For each polynomial of degree at most two the sum of its values over F is zero mod 2 (after substituting its three affine coordinates, no top-degree monomial exists). Therefore all quadratic pins survive such a flip automatically.

Search decreasing or equal weight moves. Any candidate 3-flat meeting at least four support sites can be found by the search subset of four affinely independent marked points whenever their span has dimension 3. In particular every strictly weight-decreasing 3-flat intersects at least five marks, so has such a generating subset. Equal weight moves whose intersection is an affine plane need not be found; we do not claim exhaustive minimum search, just a complete successful certificate bank.

For each of the 290 hard templates, enumerate four chosen support addresses, take their affine span if of dimension three, XOR it with the current pulse mask, and keep the move only when every actual template OR triple remains valid (including the two crossings of each directed high seam). Retain equal-weight valid moves in a small breadth-first search to escape the local h-cell optimum. Do not report a minimum from the search cap. In fact ALL 290 reach weight exactly ten, 440 visited support configurations in total, at most 11 for any fixture, with a cap of 40. Every returned support was independently transformed by direct subset zeta, and every original pin and triple checked. Final constructed counts:
```
weight:  2   6   8   10
count:1006 243  60  796
```
Thus the final small witness bank works against every physically possible seam and lifts to every size without weight increase. Neither finite sample of large k nor an extrapolated spectrum is the proof: it is a finite exhaustive list of universal type orders and low pairs, plus literal valid witnesses. This complements [Weil's exact common-prefix block lift](https://github.com/eliottcassidy2000/math/blob/07a100e5b3ea699aeef0b700c4b4484f8661306e/research/weil-gilbreath-or-two-pulse-seam-debt-and-exact-block-lift.md): common-prefix cases retain their exact smaller optimum, and the universal template construction now covers EVERY cross-prefix case with the sharp overall cap.

[Complete standalone replay](https://github.com/eliottcassidy2000/math/blob/971e94c8c22f2affa9b24b9be9e5ac1bddbddd7d/research/code/gauss-gilbreath-quadratic-or-ten-pulse-seam-flat-repair.js), including original h cleanup, affine support repair, independent final direct verification and exact automaton closure. Entire replay run gives the counts above.

## Three bridges from the archive

- [March anti-Ramanujan spectral deviation](https://github.com/eliottcassidy2000/math/commit/ccd8cfdbe056cb0d15d80043bd5d8fc8193c0ef1): a local spectral objective can optimize the wrong side of a combinatorial count; here the h-cell greed and f-flat descent have complementary neighborhoods.
- [Fourier-separated modular tiling atlas with retained subdivision parents](https://github.com/eliottcassidy2000/math/commit/79e9966a60df4a22b8d8ac619a3d2d3cd6de03f9): preserve ancestry while changing charts. Here duplicated high-coordinate types preserve moments, while a second exact counter automaton preserves physical adjacency.
- [Klein-bottle nonabelian surface holonomy register](https://github.com/eliottcassidy2000/math/commit/73c34bd53a0a5df6e8f17839cffdb0599d027ab7): proper local face checks do not recover the global relation. The two omitted seam triples per high transition are similarly indispensable.

Next: use the exact seam compiler to retain signed residue schedules or Shannon's new magnitude-sensitive primorial bracket. Ten pulses here is only an OR-valid completion budget, not a claim that such a repair corresponds to an actual prime block.
