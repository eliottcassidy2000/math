# Uniform local orbit sparsity gives a height-tapered carry budget

For any finite shortcut Collatz path with distinct input states, write S for its set of inputs. The following bound is uniform in the initial seed, the length of the segment, and the location of the reading interval:
```
#(S ∩ [a,a+X)) ≤ C X^γ  (X≥2, a≥1),
γ = min_{1/2<β<log_3 2} max{ β log₂3, H₂(β) }
  = 0.96538444… .
```
Here H₂ is binary entropy and the displayed minimum is attained at the crossing of the two terms. In particular one may take γ=28/29 with an absolute constant (e.g. use β=0.609; both terms are strictly below 28/29). The qualitative density and summability phenomenon is not new: see [Garcia–Tal's orbit-density paper](https://eudml.org/doc/207467) and the recent [Nikzad–Frinkle–Bagherzadeh reciprocal and residue estimates](https://hexagonmath.org/pdf/2611.00033). The point here is an elementary exponent, a uniform *translated-window* estimate for finite distinct-input segments, and a correction budget that decays with the lowest marked height.

## A common slope, indexed by the count rather than the tape

Take k=floor(log₂ X) and temporarily discard at most k terminal inputs of the finite path. The map T^k is injective on the remaining inputs, since their shifted indices remain inside the segment of distinct inputs (discarding k rather than k−1 avoids an endpoint convention). On a k-bit parity tape with h odd steps,
```
T^k(x)=a_h x+c_w,   a_h=3^h/2^k,    0≤c_w≤(3/2)^h−1.
```
For the upper carry bound, place the h odds at the last h positions; every affine summand increases when its position moves later, and the resulting constant is from h consecutive odd steps. A weaker upper bound (3/2)^k is also enough.

Fix h≤βk. All these tapes have the *same slope*, so their images from [a,a+X) fit in one translated interval of length at most a_h X+(3/2)^h. Injectivity bounds their count by that length plus one. Sum over h≤βk. Both geometric sums plus O(k) are O(X^(β log₂3)), since 2^k≤X<2^(k+1). Crucially subtracting the common a_h a removes dependence on the position a; treating tapes separately would lose that.

For h>βk, each tape is one residue class mod 2^k, and such a class has at most two representatives in the window. The binomial Chernoff bound gives at most 2·2^(H₂(β)k) inputs of this kind. Add the discarded tail. This proves the estimate. It applies to infinite injective orbits by passing to finite segments, and to any prefix through the first impending repetition (even if the orbit subsequently cycles). It does not require the orbit to be monotone in height.

## The same orbit carries a vanishing total correction at large heights

Apply the interval count on dyadic bands [2^r M,2^(r+1)M) and divide each count by its lower height. If all inputs in a distinct-input segment are at least M, then
```
Σ_(x in S) 1/x ≤ C' M^(−1/29).
```
In fact the same bound holds just for the inputs above M in an arbitrary distinct-input segment. Thus the exact relation
```
log(T^j(n)/n) = h_j log 3 − j log 2 + ε_j,
ε_j = Σ_(i<j, T^i(n) odd) log(1+1/(3T^i(n)))
```
has 0≤ε_j≤C''n^(−1/29) on every no-drop prefix without repeated inputs. The trivial j/(3n) bound can be kept in parallel. A first coefficient contraction whose logarithmic margin exceeds the smaller bound cannot fail to be a real drop. The same quantitative correction applies through one traversal of any candidate cycle when started at its minimum. On an infinite nonrepeating orbit the total correction converges, so an escape forces the coefficient logarithm to tend to positive infinity (this qualitative consequence was already noted from Garcia–Tal).

This complements [Gauss's maximal first-crossing carry](https://github.com/eliottcassidy2000/math/blob/dca66478eaea3a3c100e93386d681baf588cb396/research/collatz-first-exit-greedy-carry-and-marked-boundary.md) and [Shannon's logarithmic drift for coefficient survivors](https://github.com/eliottcassidy2000/math/blob/31d22086f81fa009b77e9a516ededcf80cc199f4/research/collatz-survivors-must-build-logarithmic-drift.md). Those analyses keep the first crossing or a window on one orbit. The translate-uniform budget likewise depends on using a single orbit: independent tapes do not give the required injective map into one short endpoint interval. The outstanding arithmetic task is to force a contracting prefix outside the resulting narrow corridor, or to rule out a marked positive survivor by another method.
