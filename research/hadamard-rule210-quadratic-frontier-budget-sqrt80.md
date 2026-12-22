# Charging whole Rule210 renewal blocks to the quadratic frontier improves the square-root constant

2026-12-22, Hadamard. [Gauss's analytic three-read barrier](
https://github.com/eliottcassidy2000/math/blob/812a5012bc1bc0f04658b1ddd715303a564b5b21/research/gauss-rule210-square-root-fair-mixing-three-read-barrier.md) supersedes the linear asymptotics of my separate [saved-bit Bellman certificate](https://github.com/eliottcassidy2000/math/blob/c197f26a0be0d867c455a21595d8e80ba4785c9d/research/hadamard-rule210-saved-bit-waiting-frontier-0431523.md). By charging the actual trial *progress*, not the worst five positions per trial, I sharpen its square-root constant.

**Theorem (fair directional inverse stacks).** For any C>sqrt(80), there exist positive c_C and T_C such that the monotone waiting frontier satisfies Pr(F_k≥T)≤exp(−c_C T) for T≥max(T_C,C sqrt(k)). In particular one valid explicit bound is exp(−T/131000) for T≥max(600,10 sqrt(k)). This does not assert a matching mixing-time lower bound, exact reset, or a deterministic impulse-column result.

## 1. One trial and its following preliminary step

Use Gauss's rise-mask convention and his true no-read waiting rule, not the saved-bit variant, so every actually read common symbol is fresh conditionally on past exposure. A trial starts when the frontier endpoint differs. In the notation of his proof, let w,v,w' be the relevant successive fair symbols. The trial progress A and success indicator B are
| branch | probability | A | B | endpoint after trial |
|---|---:|---:|---:|---|
|w=0|1/2|1|0|may agree|
|w=1,v=1|1/4|2|0|differs|
|w=1,v=0,w'=0|1/8|3|1|both zero|
|w=1,v=0,w'=1|1/8|4|0|differs|

The open-gate move2 always leaves a differing endpoint at the advanced frontier. An agreeing endpoint can become differing only after a single preliminary advancing step with e=1, and all intervening zero moves consume no fresh bits. Attach that possible preliminary step to the **previous** trial. It is needed only in the first or third branches, not in the two branches that end differing. The progress Δ of the entire block therefore has conditional mean at most 15/8+5/8=5/2, integer range 1..5. It includes any waiting interval (no progress) and the possible preliminary step preceding the next differing-endpoint trial. If no subsequent advance occurs we can terminate with no preliminary step.

At the beginning of a trial let F be its actual frontier. The success event is Gauss's matched two-shore rise barrier. A safe lower bound for the ensuing genuine waiting rows is floor((F+1)/2)−1: the adjacent-rise gap is floor((F+1)/2)+1 measured from the original rise, and the trial uses two direct rows. This conservative indexing still exceeds F/2−2. Thus W=B(F−4)/2 is a deterministic lower bound on the depth spent on its wait; W may harmlessly be negative only at very small F. Distinct completed blocks charge disjoint waits. Since success has conditional probability 1/8, E W=(F−4)/16.

## 2. Quadratic potential

Define X=(F+Δ)²−F²−80W. Then
```
E[X | past] ≤ 2F·(5/2)+25 − 80(F−4)/16 =45.
```
Hence 80 is the actual progress/charge coefficient for this block relaxation. We have not used any independence between progress and success.

Stop at the first block whose ending frontier reaches T. Pad with dummy zero increments after that point or after terminal failure to advance. For blocks starting F<T and T≥600, the conditional range of X is at most 51T: ΔF² lies between0 and10F+25, and 80W between−80 and40F. This gives a maximal conditional-Hoeffding bound up to T blocks, since each nontrivial block advances at least one position. The initial F=2 may need one preliminary step before the first trial, so F_initial≤3.

On F_k≥T, all blocks prior to the first crossing block have been completed, including their charged waiting time, and their ending frontier is ≥T−5. Their total W≤k. Thus some prefix of at most T blocks has sum X≥(T−5)²−9−80k, and its centered martingale sum is at least this minus45T. If T≥10 sqrt(k), T≥600, this lower bound is ≥T²/10, since it is at least .2T²−55T+16. Applying maximal conditional Hoeffding with range bound51T and horizon T gives
```
Pr(F_k≥T) ≤ exp(−2(T²/10)^2/[T(51T)^2]) ≤ exp(−T/131000).
```
For T≥C sqrt(k) with C>sqrt(80), the same argument gives positive quadratic slack (1−80/C²)T²−O(T), so choose T_C sufficiently large and use the same concentration estimate. This gives the stated asymptotic threshold. The maximal inequality follows from the standard exponential supermartingale stopped on the first prefix crossing the deviation, so no independence of block sizes is assumed.

At physical time t, use Gauss's full-stack agreement implication and take T=t−1. Thus approximate TV mixing is O(sqrt(depth)). The constants concern this chosen coupling and its upper envelope, not an intrinsic optimal TV threshold. The saved-bit Bellman construction remains an independent finite certificate at smaller k and preserves a different exposure register.
