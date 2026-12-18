# A quadratic range for the clean-erasure plateau

For t≥300 and t+3≤e≤t²/20, the exact worst clean parallel finishing cost is **e(t+1)** in the sufficiently large high-girth regular bank. All erased matchings attain it. This extends [Euler's triple-onset plateau](https://github.com/eliottcassidy2000/math/blob/16dd9c61190770275702deea536a07d8fba7421c/research/dark-circle-clean-erasure-plateau-across-triple-onset.md) from 2t+O(1) erasures to a quadratic range, where candidate shores can grow linearly with t. No surviving lies are assumed.

The [matching attainment](./dark-circle-clean-erasures-bipartite-plateau.md) and [uniform singleton-only bound](./dark-circle-clean-erasure-plateau-uniform-to-first-triple.md) already apply for every e in this range. We therefore address ledgers with a nonsingleton flip.

## The largest plausible shore pays for the full varying support

Let R≥2 be the largest smaller shore of a plausible flip. Each such shore is a forest in the original bank, since its original cut has size at most e+t. Hence
```
R ≤ (e+t−2)/(t−1) ≤ t/16.
```
A shore of size R must cut at least (t−1)R+2−t erased edges. Those edges contribute at most one erased endpoint each outside the shore; other erased edges contribute at most two. Thus the number of erased endpoints is at most
```
2e−(t−2)(R−1).
```
This is the compression from the *largest* shore, not from just one pair.

In a plausible shore S, a nonendpoint has live degree t+1. There can be at most one nonendpoint in S: the sums of two such degrees, minus at most 2(R−1) for internal live edges, already exceed t. When a nonendpoint x occurs, the sum of live degrees at all other sites of S is at most 2R−3, because the live cut costs ≤t. Also x has a live neighbor within S, since x on its own has cut size t+1. Therefore every varying nonendpoint is a live neighbor of an erased endpoint of live degree at most 2R−3. Each such heavy endpoint has erased degree at least t+4−2R, and there are at most 2e/(t+4−2R) of them by counting erased incidences. The total number m of varying labels consequently satisfies
```
m ≤ 2e−(t−2)(R−1)+(2R−3)·2e/(t+4−2R)
  ≤ 2e−(t−2)(R−1)+(2R−3)·4t/35
  ≤ 2e−7t/8.
```
For the last inequality the compression increases with R, and at R=2 it is 31t/35−2≥7t/8 for t≥300.

## Uniform decoder without knowing which candidate is true

For a candidate shore S, define c(S)=|δ_live(S)|; its residual lie allowance is t−c(S). If two candidates differ only at v, the XOR of their live cuts is the live singleton cut at v, so c(S)+c(T)≥t+1−a_v where a_v is the erased degree. The separation they need in a fresh batch is consequently at most t+a_v. This argument handles *any* one-site difference without distinguishing a pair, triple, or larger flip.

Give v fresh comparison degree t+a_v+2. If two candidates differ in h≥2 places, where h≤2R≤t/8, their fresh comparison distance is at least h(t+2)−h(h−1)≥2t+1, sufficient for all residual allowances. Bipartition the forest induced by the varying labels U; take degrees min(t+2,p−1) on each independent side of size p, to within one parity incidence, then fill the remaining degree demands using outside references. The same deficit calculation as in the [no-triple proof](./dark-circle-clean-erasure-plateau-uniform-to-first-triple.md) bounds cost by
```
m(t+2)/2 + 2e + (t+3)²/4 + 1
≤ e(t+1) + 3e − 3t²/16 + 5t/8 + 13/4
< e(t+1).
```
Here 3e≤3t²/20, so the lead remains quadratic. This proves all nonsingleton ledgers are cheaper than the erased matching. The proof uses the forest model for the original small cuts and does not transfer unchanged to a dirty surviving bank.

## Archive connections

- [Platonic pole ranks](./exponential-integral-platonic-pole-stabilizer-ranks.md) keep a marked local pole fibre before taking a global trace; here the largest marked flip, not a representative two-site projection, sets the support bound for all flips.
- [Prime-gap horizon and Pisano mark](../05-knowledge/results/prime_gap_horizon_golden_pisano_p2qr_20261209.md) stresses that truncating a gap list need not preserve current conservation. Here the cut-XOR identity is taken on the actual live bank, with the erased edges excluded from both candidates.
- [First 111 versus first descent](./collatz-first-triple-versus-descent-ternary-young-boundary.md) separates a geometric boundary from the first actual hit. Here boundary eligibility alone does not decode a history: actual residual allowances are turned into explicit fresh comparison distances.
