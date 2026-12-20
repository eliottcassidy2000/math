# Combining the 64-guard rewrites with individual-mask obstruction gives 0.946365514

Apply the [same-period rewrites](https://github.com/eliottcassidy2000/math/blob/34c43c91e9d012873de54b491e77d4d6c622446a/research/erdos-gilbreath-two-fold-64-guard-local-rewrite-0947.md) first. Their full-union exponent is 0.947136812349… . Then apply the [individual-mask tree certificate](https://github.com/eliottcassidy2000/math/blob/86b5c23fe7bf598e67c1c8aa6c8c7173d13d0dbb/research/shannon-gilbreath-64-guard-individual-mask-upper-exponent.md), now using the rewritten rows. This gives a sufficient prime-wheel scaling exponent **strictly below 0.946365514** per hidden bit. It keeps the same 10496-site period and all 64 independent two-fold switches.

The obstruction table lists representative phase u, union threshold G, and lower threshold k of individual-mask coverage:
```js
const T=[[1,71,98],[311,153,159],[789,145,152],[955,144,148],[1063,142,152],[1071,140,145],[1419,124,125],[1503,165,166],[1731,127,133],[2331,130,140],[2479,193,195],[2595,158,224],[2847,145,151],[2955,132,139],[3133,186,191],[3251,151,158],[3347,172,184],[3441,148,152],[3647,158,160],[3701,142,159],[4287,172,194],[4435,177,179],[4507,135,138],[4931,158,169]];
```
For every listed u and its reflection P−u, the graph at length k−1 contains an unanchored tree, using the actual physical switch edge multiplicities. The prime-wheel lower certificate persists at finite length kp/P−O(1) by the argument in the linked note. Thus it suffices to include the scaling primes only below Pn/k+O(1) in those 48 classes. Keep all original cutoffs elsewhere. The decrement is
```
2*10496/(64*5120) * sum(1/G - 1/k) = 0.00077129908576...
```
For exact verification use the JavaScript from the preceding certificate, starting from the rows *after* the edits in the rewrite proof and replacing T by the table above. The integer-rounded lower bound on the decrement has numerator 771299085755 at scale 10^15. Combining it with the rewrite proof's integer upper bound proves the stated inequality. All 24 representative and 24 reflected tree checks passed. This is a sufficient exponent, not an assertion of exact best individual-mask price for this template or global optimum. Actual prime realization remains conditional on Dickson.
