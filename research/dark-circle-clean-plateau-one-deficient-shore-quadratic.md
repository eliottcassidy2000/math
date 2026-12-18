# Two sharper forest counts extend the quadratic clean-erasure plateau

For sufficiently large t and t+3≤e≤t²/10, the exact worst clean finishing cost remains e(t+1). This doubles the range of the [quadratic-range theorem](https://github.com/eliottcassidy2000/math/blob/33deb79c8f29dc0ff8c8f07784cf18fd9d0af5db/research/dark-circle-clean-erasure-plateau-quadratic-range.md) while retaining its high-girth regular bank, balanced erased-matching witness, and fresh-read decoder. It does not address surviving lies.

The previous theorem covers e≤t²/20, and its singleton-only proof applies unchanged for larger e. Hence assume t²/20<e≤t²/10 and a nonsingleton alternative exists. Write R≥2 for the largest plausible smaller shore. The original forest cut gives R≤(e+t−2)/(t−1)≤t/9 for sufficiently large t. The previous theorem bounds the erased endpoints by 2e−(t−2)(R−1), and confines every varying site outside them to a live neighbor of an erased endpoint of live degree at most 2R−3. Keep exactly these same statements and improve how we count those heavy endpoints.

Let H be their set. Each has erased degree at least t+4−2R. The erased edges induced by H form a forest, so their number is at most |H| (indeed at most |H|−1 when nonempty). Thus the erased incidence total on H is at most e+|H|, not 2e. In particular |H|≤e/(t+3−2R)≤9t/70. The number m of varying labels satisfies
```
m ≤ 2e−(t−2)(R−1)+(2R−3)·9t/70.
```
For R=2 use the unrounded bound |H|≤e/(t−1), giving m≤2e−9t/10+O(1). For R≥3 the displayed compression increases with R and at R=3 gives 2(t−2)−27t/70, more than 9t/10. Hence m≤2e−9t/10+O(1) uniformly.

Give v demand t+a_v+2, where a_v is its erased degree (zero for nonendpoints). The live-cut XOR argument of the earlier proof applies without change for one-site differences. For a difference of h≥2 sites, h≤2R≤2t/9 and h(t+2)−h(h−1)≥2t+1. Thus any fresh comparison graph meeting the demands decodes.

Bipartition the forest induced by the varying sites. If m≥2(t+3), one part has at least t+3 sites and can meet the entire baseline t+2 up to one parity incidence. Only the other part can lose a quadratic number of incidences. Allocate fresh internal degrees as in the earlier proof and finish with exterior references. The cost is at most
```
m(t+2)/2 + 2e + (t+3)²/8 + 1
≤ e(t+1) + 3e − (13/40)t² + O(t)
≤ e(t+1) − t²/40 + O(t).
```
If m<2(t+3), use only exterior reads: cost at most m(t+2)+2e=O(t²), whereas e(t+1)>t²(t+1)/20. Thus every nonsingleton ledger fits. The two improvements use different information: the erased-edge forest saves incidences in the varying support, while the bipartition makes the large side pay no quadratic deficit.
