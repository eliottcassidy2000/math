# The exact precision budget for detecting any pullback defect

The [marked extension register](https://github.com/eliottcassidy2000/math/blob/1dc720d091604e30ccb6a1acfdf8ddf69f35562c/research/dvr-pullback-defect-one-extension-register-all-precisions.md) computes all clipped corrections. If we only need to decide **whether they all vanish**, there is a substantially smaller exact read budget. It works with unequal Smith lists and sparse independently writable comparison entries.

Let a_i be the first constraint's Smith depths and let b_j be the second cokernel's Smith depths, with ∞ for a free direction. Permit X[j,i] to range in π^w_ji O, independently, where floor ∞ means forbidden. Ignore a slot if w_ji ≥ min(a_i,b_j). For every remaining slot form the closed integer interval
```
I_ji = [min(a_i,b_j), max(a_i,b_j)].
```
With b_j=∞ this is the ray [a_i,∞). The exact minimum number of depth queries, each returning the full correction length (or just its vanishing), is the minimum hitting number of these intervals. This holds even for a deterministic adaptive protocol measured in worst-case reads. It tests all-depth additivity, not the full extension or the numerical profile.

## Visibility and optimality

At depth h, one component of a comparison generator is nonzero iff
```
v(X[j,i]) + max(0,h-a_i) < min(h,b_j).
```
For a finite valuation v<min(a_i,b_j), the nonzero depths form [v+1,a_i+b_j-v-1], containing I_ji. A free direction instead gives [v+1,∞). The narrowest possible visibility set is exactly I_ji, attained by taking valuation min(a_i,b_j)-1. The floor assumption ensures that this value is allowed. A comparison image is zero iff every generator is zero; other entries cannot cancel the witness to nonvanishing.

Consequently a hitting set of the displayed intervals detects every nontrivial comparison. For necessity, run any deterministic protocol against the identically zero comparison. If it never asks a depth in I_ji for some slot, changing just that entry to its narrowest nonzero value leaves every response along the zero transcript unchanged. This also proves necessity when queries return exact lengths rather than bits. For finite intervals a greedy rule picks the earliest right endpoint of any interval still unhit; it removes all intervals containing that point. The chosen witness intervals are pairwise disjoint, certifying optimality; if only rays remain, one point at their largest left endpoint suffices, and a remaining ray is disjoint from all chosen witness intervals. A tie can be broken arbitrarily.

For example, first depths (2,8) and second depths (3,9) need exactly two queries: [2,3] and [8,9] are disjoint, and 3,8 also hit the cross intervals. One depth per distinct first exponent always suffices, but need not be optimal: with a single second depth b, querying b covers every interval. The exact [weighted matching law](https://github.com/eliottcassidy2000/math/blob/6208234a460cd5badcb477aec1dcb16363922961/research/littlewood-clipped-pullback-defect-sharp-smith-envelope.md) is needed if the task is instead to maximize the length at a chosen depth.

This separates input precision from observation precision in the [named Ferrers bank](https://github.com/eliottcassidy2000/math/commit/3f5c3f6332ba5658eb7572252d64f946ff5d3d9d). It assumes ordinary DVR constraints and independent allowed writes. It does not assert equality in the [original Lean pullback inclusion](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L285-L289) or provide Frobenius descent.

## Wrong answers: adaptive and fixed budgets separate

Suppose the depth oracle reports only zero/nonzero, at most e individual answers may be wrong, and depth reads may be repeated. Write τ for the interval hitting number and assume τ≥1. Then the exact worst-case budgets are
```
fixed queries:     (2e+1) τ
adaptive queries:  (e+1) τ + e.
```

For a fixed bank, query each depth of a minimum hitting set 2e+1 times and take majorities. Conversely the all-zero word and an isolated-interval alternative must have answer strings of Hamming distance at least 2e+1, since otherwise their radius-e balls intersect. A disjoint witness family of τ intervals supplies the matching lower bound.

For the adaptive upper bound, work through a minimum hitting set, querying a depth until it has e+1 zero answers or e+1 nonzero answers. Stop with “nonzero” at the first confirmed positive, or “zero everywhere” after all tests are exhausted. A completed test takes e+1 truthful answers and at most its share of the total e wrong ones, so the worst cost is at most (e+1)τ+e.

For the lower bound, restrict to the zero profile or the single-slot comparison with the narrowest visibility window in one of τ disjoint witness intervals. Follow the zero transcript to just before the last interval is about to accumulate its (e+1)-st zero; all others already have e+1 zeros, while this one has e. The transcript cannot end sooner because that last alternative is still consistent. Now give a nonzero answer on each of the next e queries in that interval, and zero to queries outside it; then give zero everywhere. The all-zero profile is consistent with the entire transcript, using only e lies. Until the next zero answer in the marked interval the other profile also remains consistent, having paid only for the e earlier zeros in that interval. Thus the algorithm must accumulate at least e+1 zeros in each interval and e extra nonzeros in the last one. Queries outside the intervals only increase the price. With τ=0 neither budget is needed.

The noisy bound concerns binary reports with physical rereads, not an arbitrary error model for numeric valuations. The noiseless finite-list interval test was separately obtained in [this calibration note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2e8968c57790668a7297e1f1ed586002c214e0c0/research/riemann-pullback-smith-splitting-exact-precision-calibration.md).
