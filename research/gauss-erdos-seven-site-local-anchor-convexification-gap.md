# The seven-site convexification threshold for the short-LCM anchor knapsack

Extend the [leading-power period budget](https://github.com/eliottcassidy2000/math/blob/5dff9e7b1643c16aa8404f321fb6d54f07dd1a7e/research/gauss-erdos-positive-lcm-leading-power-anchor-knapsack.md) and [Erdos's seven-site named anchor threshold](https://github.com/eliottcassidy2000/math/blob/6221336ef7dc8d943393614b44f3a1fb9b5aa054/research/erdos-multisite-anchored-triple-lcm-ledger-sharp-seven-site-threshold.md). This concerns homogeneous square-powerful moments, and a resource relaxation, not full pointwise means.

At prime p let a_p(k) be the best actual local exponent using depth at most integer k, and U_p the upper concave hull of those points (with constant continuation after saturation). The fractional relaxation permits using U_p(b_p) at real depth b_p, under sum b_p log p<=log M; let its score be E_frac. The actual joint integer score is E(M).

**Results.**
1. For n<=6, E_frac-E(M)<= (n-1) max_p log p (with n>=3).
2. For n=7,
```
E_frac-E(M) <= max_p [( (3-2sqrt(2))/2 ) K_p + 6] log p.
```
The coefficient (3-2sqrt(2))/2=0.085786... of depth is sharp **locally**, even in a single disjoint 4+3 valuation tree. This is a different sharp loss from the independent-marginal 1/4 depth loss: here we retain the joint local path and convexify its budget curve.

## Why one fractional prime suffices

The upper concave hull consists of line segments between actual integer options. Fill all slope segments in decreasing order of score per log-period cost, stopping at budget. Since each hull has nonincreasing slopes, this allocation is feasible; ties can be ordered so only one segment globally is partly filled. Every other prime is at a literal integer hull vertex. Rounding the one fractional prime to an actual affordable option is the only source of loss. This is the exact single-budget multiple-choice convexification argument; it makes no assertion that different marks can be independently chosen within one prime.

## The local untruncated curve

Replace the thresholded weight by p^(v/2), so at depth t the path reward is integral of the slopes (m/2-1), where m is the number of roots in the occupied residue ball. Stop when slope is nonpositive (the budget is an upper bound). Let f(t) be the maximum score available by real depth t across all paths; all tree breakpoints are integers. Each individual path's budget curve is concave, but their maximum need not be. The actual score at an integer depth lies between f(k)-n/2 and f(k): the only difference is sites whose min valuation equals one, each losing exactly 1/2. This bound also holds after maximizing over affordable depths and truncating at max(K_p,2), since no profitable untruncated continuation exists beyond K_p.

For n<=6, any split has at most one child of size>=3, or consists of two size-three children (possibly preceded by a common trunk). In the latter case both have slope 1/2 until one drops below three, so the longer child dominates. Thus f is concave. Its maximal slope is n/2-1; rounding any real b down costs at most that much, and comparing actual to untruncated loses at most n/2. Because the actual concave hull is <=f, the local gap is at most n-1. Apply the one-fractional-prime argument.

## The first nonconcave split: seven sites

The only competing positive slopes possible are a 4+3 split. All preceding positive path slopes are common (at this split all seven roots are involved). Write h for the depth duration of the four-way child after the split. It then either stops or retains a triple up to depth d4>=h. The other triple persists through d3. Depths here are relative to the split and its additive score is omitted. The four-child path earns t for t<=h, (t+h)/2 for h<=t<=d4, and plateaus at (d4+h)/2. The other path earns min(t,d3)/2.

If d3<=d4+h the second path never strictly overtakes, and f is concave. Otherwise the challenger overtakes at d4+h, after the plateau. The concave hull replaces the portion from (d4,(d4+h)/2) to (d3,d3/2) by one chord. Its maximum excess occurs precisely at the catch-up t=d4+h, and equals
```
gap = h(d3-d4-h)/(2(d3-d4)).
```
Writing k=d3, d4>=h implies gap<=h(k-2h)/(2(k-h)). For 0<=h/k<=1/2 this is at most [(3-2sqrt(2))/2]k, attained at h/k=1-1/sqrt(2). Since k<=K_p, we get the stated coefficient. Rounding to integer budget and restoring activation add at most (7-1) depth units, as in the six-site argument. The actual hull is bounded by the untruncated hull, so these errors are charged only once at the fractional prime, not accumulated across all primes.

For sharpness choose fixed p>=5, K large and h nearest (1-1/sqrt(2))K. Offsets
```
0,p^h,2p^h,3p^h; 1,1+p^K,1+2p^K
```
have d4=h and d3=K, with the disjoint split at the first digit. At budget 2h, the hull chord excess is the computed expression, up to O(1) activation and rounding. Thus the local asymptotic coefficient cannot be reduced. Global attainability of the same loss with arbitrary additional active primes is not claimed.

Three archive lenses: [shared convex envelope for noisy multipartite marks](https://github.com/eliottcassidy2000/math/commit/a19113a87ab99116ee135ad73418d5b0eefd6234) distinguishes a valid convex relaxation from a joint realization; [all-order exact prefix recovery via envelope crossing](https://github.com/eliottcassidy2000/math/commit/1e81bb15931be8ac1854faf9fb300c99d193ce50) suggests evaluating the error at the crossing rather than at endpoints; [single-speed LCM outlier mechanism](https://github.com/eliottcassidy2000/math/commit/cd6df45188f035f684435acc3383a350da4de32c) motivates a single physical terminal price (used here in addition to the previous archive link; the new theorem is the seven-site convexification law).
