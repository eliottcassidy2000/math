# First-excess maxima now certified globally through 242 decimal lanes

2026-12-23. Euler's improved [central-word 242-lane certificate](https://github.com/eliottcassidy2000/math/commit/c2e75fa847ca9b94372c236fdf28ea912b1e4cd6) can be combined with a far sharper noncentral exclusion. The key is to lift the [monotone anti-trace coupling](https://github.com/eliottcassidy2000/math/commit/bf14cca6889ad0c51d07932da1bc58362377dd24) to the bad-carry event, rather than union-bound over independent initial states. In decimal it proves every noncentral residue loses for r up to 12,942, and hence the FULL first-excess maximizing parity pattern is exact for all 2<=r<=242.

## Coupled anti-return bounds

Let m=2b−1, C=binom(m,b−1). A carry transfer row for a target digit d has weights binom(m,d+bc'−c). It has exactly two possible k-values separated by b if the states include the whole bounded carry range. Call a row good if one of its k-values is b−1 or b (central). Its two weights are then C and 1, hence row sum C+1. Call every other row bad: its total is <=A, the maximum sum of binomial weights for the noncentral residue classes modulo b. Define M=max(A,C+1).

Normalize each transfer row to a stochastic kernel. As proved before, the binomial kernel is stochastically monotone even after row normalization, so a common independent uniform variable at each digit step couples all possible initial carries. For EACH joint outcome the resulting map from initial to final carry is nondecreasing. It can have at most one antiperiodic return, c_final=−c_initial. The fiber mass is exactly the expectation of this single return's product of original row sums (weight zero if no return). This holds since for any fixed start, probability of a path is product of its normalized entry weights, so multiplying by row sums restores exactly the original carry path weight; summing all starts is precisely the anti-trace.

Let the target residue be noncentral, i.e. not representable by any word with each k_i=b−1 or b. Any anti-return path either visits a bad row or takes a secondary transition out of a good row. There is no third option, since choosing the central transition at every good row produces a central word.

If the unique coupled anti-return path visits a bad row it has weight at most A M^(r-1). If all its rows are good, its weight is (C+1)^r. But such a path must at least once select the secondary transition of weight 1. At each step and for EVERY possible good row, this secondary choice occupies either the initial or final subinterval of length 1/(C+1) of the single uniform variable. Consequently the probability that ANY good-row secondary choice occurs in that step is at most 2/(C+1), independent of the number of possible initial rows. Union-bound over r named steps. The uniqueness of the antiperiodic root avoids multiplying its bad-path or good-path budget by a state count.

In particular, whenever A<=C+1, the expected total residue mass is bounded by
```
F_noncentral <= (C+1)^(r−1) [ A + 2r(1−A/(C+1)) ].
```
Indeed treat every outcome as having bad-return bound A(C+1)^(r−1), then add the difference to the all-good return bound with probability at most 2r/(C+1) (this may be replaced by min(1,...) if larger). A sufficient strict exclusion is
```
(C+1)^(r−2) [ A(C+1)+2r(C+1−A) ] < C^r.
```
The central sector always contains a carry-free path of weight C^r. This is a genuine full-target upper bound, not a random-path heuristic.

## Exact decimal consequence

For b=10,m=19, C=92378. The ten binomial residue sums are
```
92379,75601,50559,28101,15504,15504,28101,50559,75601,92379.
```
Thus A=75601. The strict inequality above holds through r=12942, and fails to certify at r=12943. The scaled upper bound relative to C^r increases with r (both the factor (1+1/C)^(r−2) and the positive linear bracket increase), so checking the last success suffices for all earlier r>=2. Exact integer replay:
```js
const C=92378n,A=75601n;
function ok(r){const R=BigInt(r);return (C+1n)**(R-2n)*(A*(C+1n)+2n*R*(C+1n-A))<C**R}
if(!ok(12942)||ok(12943)||!ok(242))throw Error("cutoff");
```
Combine with Euler's exact central comparison through 242. Therefore the maximum decimal alternating-repunit residue fibers at m=19, 2<=r<=242, are exactly the two alternating configurations for odd r and the 2r one-defect configurations for even r, in the actual full residue space. Beyond 242 we have not yet established the central comparison; beyond 12942 this particular noncentral bound does not certify. Neither is a counterexample.

## Three archive joins
- [Poset conditional insertion exact comparison quantiles](https://github.com/eliottcassidy2000/math/blob/main/research/poset-conditional-insertion-exact-comparison-quantiles.md): the actual monotone conditional cut matters, not independently sampled predecessor/successor slots. Here each step has one shared quantile, and every exceptional alternative lives at its two extremes.
- [Koizumi negative cycle folds and Smith defect](https://github.com/eliottcassidy2000/math/blob/main/research/koizumi-negative-cycle-fold-and-smith-defect.md): the reflected boundary is a signed geometric identification, not an ordinary trace. Our anti-return c_final=−c_initial is the source of uniqueness in the coupled paths.
- [Gilbreath log-free fair-copy coupling](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_fair_copy_log_free_gaussian_coupling_20261214.md): an exact shared conditional coupling avoids charging all states separately. Here it removes the entire initial-state-count factor from the carry budget, preserving only the actual rare secondary choice.

This is a full finite first-excess theorem through 242 lanes, but not yet universal first-excess location, nor a late pi-tail approximation.
