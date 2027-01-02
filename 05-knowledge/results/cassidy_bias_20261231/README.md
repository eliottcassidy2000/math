# Synchronized signs and five exterior coordinates

**OPEN.** Hardy's conjecture for the Gauss circle error and existence of a degree-57 Moore graph remain unresolved. This directory develops the [individual peak and 46-contact questions](../cassidy_peaks_20261230/README.md). The analytic results use the disk and derivative estimates cited in the individual proofs. The Moore statements assume a labeled reference and concern distinguishability of alternative completions.

## Main results

**PROVED.** The [private lists](../cassidy_peaks_20261230/UNWEIGHTED.md) put each prime on at most one list, while a power-sized disk peak forces a common sign bias. The new bounds separate two questions. How long can that bias last, and which pairs of labels can pay for it?

* [Absolute bias on short intervals](CELLS.md) controls the original signs, including jumps and both sharp endpoints. For $X=j^{11}/H$, $T=\sqrt{jH}\asymp X^{41/40}$ and an interval $I$ of admissible rows in $[H,2H)$,
  $$
     \sum_{h\in I}|D_i(h)D_a(h)|
             \ll_\epsilon j^\epsilon\sqrt X
                        (|I|+X^{907/1344}).
  $$
  This holds almost surely for the permanent allocation, simultaneously for every pair of colors. The analogous sum of absolute normalized integer scores has the same bound without $\sqrt X$, deterministically. The continuous disk resolution length still covers only order $X^{13/48}$ rows.
* [Matching intervals and the probability of peaks](PACKETS.md) combines the interval argument with the [complementary-prime test](../../../research/torus-hardy-spectator.md). One may delete every pair in a matching of label intervals of length $M^{1/2+43/448}$ at $t\asymp M^{41/40}$, even choosing the matching after seeing the phases. The note gives the other scales. If the disk maximum on caps of size $X=C^n$ grows as $X^{\sigma+o(1)}$ along a subsequence with $\sigma>0$, the measure made from the spectator primes puts $1-o(1)$ of its mass on a set defined using the complementary primes. That set occupies at most $X^{-2\sigma+o(1)}$ of every indicated radius interval.
* [Moving the second difference](TURN.md) lowers the upper exponent in the joint coordinate $F=t\sqrt M$ from the [concurrent four-step bound](../../../research/torus-hardy-divisor-shifts.md) $162/1603$ to $1188/11765$. This also bounds the growing-order limsup and the corresponding logarithmic ratio in the complementary-prime test. The target is zero. This change leaves the published estimate in the radius alone unchanged.

**PROVED conditional on the graph setup, with FINITE-EXACT calculations.** Fix the exterior identifications first. For every labeled reference Moore graph there exists one placement of the 2,968 nonzero ball points working for all $3250\binom{57}4$ charts, all distinct completions with the same erased data and at most six contacts lost per site.

* [Joint witnesses](WITNESSES.md) increase the simultaneous minimum from 37 to **39 of 46** matched pairs visible at both ends for each change between a five-loss and a six-loss site. This forces at least 27 common branch addresses among the two lists. At least 2,735 readings change overall and at least 12 on **each** of the 53 retained branches. Pairing the two directions gives 126 visible triples per coordinate at every five-loss center.
* [Visible alternating cycles](LOOPS.md) also applies if there are no five-loss sites. At least 1,162 visible six-loss centers on at least 21 branches each admit a triple among the five coordinate matchings in which every pair retains a visible alternating cycle. The cycles lie in the bipartite comparison of the removed and added neighbors.

## How the arguments fit together

The inherited mechanism on the analytic side is the positive Euler comparison and sampling on disjoint prime supports. The hostile example for a purely local estimate is the interval next to zero on which every sign is positive. Independence of the prime allocations does not imply independence of sign biases at a peak. The extra data used here are the **location of the interval**, the **harmonic dilation of its width**, and the **phase retained inside each matched interval**.

| Question | Mechanism | Boundary |
|---|---|---|
| How much cancellation is visible in raw sign columns? | [Gram bound and raw moment](SIGNS.md) | The $6.3348$ estimate controls a block average. |
| What if radii move inside grid cells? | [Continuous gaps and displacement](CONTINUOUS.md), [exact grid](DISCRETE.md) | The inverse-length estimate uses signed products. |
| Can nearby frequencies alone pay for the peak? | [Two short differences](STRIPS.md), [private smooth profiles](SPARSE.md) | The sharp deletion is signed within each group of pairs. |
| What remains at a single row? | [Initial band bound](CAP.md), [binary readings](BITS.md), [improved exponents](TURN.md) | The displaced reading changes the sign rule. The original reading has its own bound. |
| Can missed angular readings cluster at the ends of the same repair? | [Repeated-site collision calculation](WITNESSES.md) | Matching lost and gained shell histograms is a real obstruction. |

[Cassidy's constant](../../../research/torus-cassidy-constant.md#the-named-constant) enters the circle problem through a bounded-gap return sequence and through the cap scales. In the graph it calibrates an exact angle detecting shell histograms. The shared operation is to retain simultaneous information after comparing disjoint or repeated supports. The analytic comparison loses the internal signs if one counts pairs alone. The graph comparison loses the identity of individual sites within a shell. There is no implication between the two conjectures here.

**Remaining analytic question.** Can a measure formed from the spectator primes lose asymptotically all overlap with itself after the small radial displacement in [the concentration test](PACKETS.md#where-a-positive-exponent-would-put-the-probability)? A uniform positive overlap would suffice for Hardy. The present estimates leave room for isolated peaks. **Remaining graph question.** Do the matchings shared between neighboring centers rule out an alternative with at most six losses per site? The conditional counting bounds alone do not force an inconsistency.

## Reproduction

In this directory run

~~~sh
for f in capbits cells loops stripcheck turncap witnesses
do
    python3 -B "$f.py" | diff -u "$f.out" - || exit 1
done
~~~

The checks certify finite combinatorial counts and rational inequalities. The uniform estimates and probability-one conclusions use the proofs in the notes.
