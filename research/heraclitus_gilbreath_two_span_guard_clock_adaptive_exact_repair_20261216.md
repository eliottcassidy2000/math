# Sharp adaptive repair of the anchored two-span Gilbreath guard clock

Keep the [two-span guard-cycle bank](https://github.com/eliottcassidy2000/math/blob/901ec20f21b9856c877d4cf3966a2f578b87ba9e/research/gilbreath-two-span-guard-cycle-optimal-chords.md). For coprime skips \(a<b\), let \(n=a+b\ge4\), and let \(t=a^{-1}\bmod n\), \(1\le t<n\). The observations on depth pairs of span \(a\) or \(b\) form one cycle on depths \(0,\ldots,n-1\), with known normalized guards zero at depths 0 and 1. The two anchored arcs have lengths \(t,n-t\). There is at most one adversarial substitution among all reports, including any fresh reports. Additional reports may use arbitrary distinct depth pairs on the same vertices, but may not repeat any pair already read.

**Full integer recovery needs exactly**
\[
\left\lceil\log_2\max(t,n-t)\right\rceil
\]
**additional adaptive reports in the worst case.** In particular skips 27 and 127 require **seven**, not the 76 fixed reports. This improves neither prime occurrence nor a uniform wall-height estimate.

## Why all the uncertainty lies on a single arc

Orient each arc from one known anchor to the other. The sum of its true signed guard differences is known (zero in the normalized model). If both observed sums pass, no report changed value. If one fails, the offending arc is known, the error allowance is already spent, and the additive discrepancy \(\eta\ne0\) is known. Each candidate bad edge on that arc fixes the entire potential vector: use the prefix sums of reports and subtract \(\eta\) at and after that edge, until the far anchor.

A fresh report from an interior vertex to either known anchor locates the candidate before or after that vertex. If the arc length is at least three, at least one anchor edge from that vertex is not in the original cycle. If the arc length is two, both anchor edges are present, but the other arc contains a known-after-decoding interior vertex when \(n\ge4\); use that vertex instead. No pair is repeated in binary search because the threshold vertices are distinct. A length-one arc has no hidden guard. This gives the bound even if new reports could be wrong when the original bank was honest: no new reports are used on that branch.

## Matching lower bound on actual synthetic folds

Take the longer arc and let its reported differences all vanish except the last edge, reported as \(-2\). For candidate edge \(i\), put true potential 2 on the interior vertices at or after \(i\) and 0 elsewhere, anchors included. If \(i\) is the last edge the true potential is all zero. Every candidate disagrees with precisely one report and the initial transcript is identical. An arbitrary fresh depth difference has at most two possibilities across this whole family: relative to its fixed value, it changes exactly when the candidate lies between the two addresses in the bad arc (or between the one available address and a fixed anchor). Hence there must be at least the claimed binary decision depth.

These are not free-register counterexamples: with normalized half-guard excesses \(e_j\in\{0,2\}\), set the true wall at depth \(j\) to \(1+e_j+e_{j+1}\) in numerical depth order. The doubled guard is \(1+2e_j\), and the chosen wall gives exactly the required next guard under the absolute-distance recurrence. Since both known starting excesses are zero, the initial wall is one. Backward cumulative sums with prescribed positive odd left seeds realize the wall as a finite parity-compatible absolute-difference cone, by the same mechanism as the [two-anchor depth cut lower bound](https://github.com/eliottcassidy2000/math/blob/2ece28bc213292156aae0238d55f09177ac0190c/research/gilbreath-one-guard-staggered-depth-cuts.md). The guard sequence is unique from the wall and starting guard, so the candidates really have distinct full walls.

## One wall height needs at most two additional reports

For the target at numerical depth \(j\), only guard depths \(j\) and \(j+1\) matter. The worst-case additional budget is exactly the maximum number of these two guard vertices lying in the interior of either **one** anchored arc (0, 1, or 2). After the syndrome, read only those among them on the bad arc, each by a fresh difference to a known vertex as before. When both target vertices are in one arc, the lower-bound family has three possible height outputs \(1,3,5\), corresponding to the candidate step crossing neither, one, or both vertices. No single fresh report can have three outcomes. With one relevant unknown the same family yields two outputs.

The count of two-read wall addresses is exactly \(|n-2t|-1\). To see this, label depth \(j\) by its cyclic position \(tj\bmod n\). The two open arcs in this position are \((0,t)\) and \((t,n)\). If \(t>n/2\), consecutive numerical depths can both be interior only in the first arc, and their starting positions there are \(n-t+1,\ldots,t-1\). If \(t<n/2\), the second arc instead has starting positions \(t+1,\ldots,n-t-1\). The omitted wrap from numerical \(n-1\) to 0 does not have both ends interior. The only zero-read wall is depth 0; the other \(n-1-|n-2t|\) walls need exactly one.

For 27/127 there are thus **39 two-read**, **113 one-read**, and **one zero-read** targets among the 153 wall depths determined by these guards. The [unanchored two-path palindromic overlap problem](https://github.com/eliottcassidy2000/math/blob/580064942937650d616fb029f7fa29d0457d71c2/research/gilbreath-two-width-cutoff-one-wrong-report-fixed-budget.md) is different: its unknown relative path shift is not precluded by the two known initial guards here.
