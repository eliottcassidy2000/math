# A varying-degree witness beats the rounded branching bound

[Kaczynski's integer branching price](https://github.com/eliottcassidy2000/math/blob/ea7b2edf03a40732e4f2183c9a1c2d6517f879a3/research/tree-broadcast-integer-branching-price-for-worst-history-tilts.md) gives a strict lower loss when the continuous tangency degree is nonintegral, and a sufficient ceiling via a fixed integer-arity subtree. The ceiling is not the true witness cost, even for a binary host. One can make a positive field using a periodic pattern of unary and binary retained levels, then use disjoint such subtrees to attain the free influence rate along a spine.

Use p=1/10 and q=1/8. The odds update is R(z)=(5+35z)/(36+4z), the correlation is 31/40, and the free maximizer is z*=sqrt(9/7). It needs side odds z*/R(z*)=36/35. The continuous tangency branching degree is strictly between 1 and 2: the maximal slope rho is below 1, so f(x)/x<1; on the other hand f'(0)=31/40>1/2. Its rounded sufficient degree is two.

## An eight-level certificate

Starting from odds 3/2, use the following retained degrees, listed bottom to top:
```
2,1,1,2,1,1,2,1
```
A degree k sends z to R(z)^k. Every intermediate value is >7/5 and the final value is >3/2. Both comparisons are rational and can be checked by this integer replay:
```js
let a=3n,b=2n;
for(const k of [2n,1n,1n,2n,1n,1n,2n,1n]){
 [a,b]=[(5n*b+35n*a)**k,(36n*b+4n*a)**k];
 if(5n*a<=7n*b)throw Error("intermediate amplitude");
}
if(2n*a<=3n*b)throw Error("cycle does not replenish");
```
Start at the observed-leaf odds infinity and apply a truncation of repetitions from the bottom upward. Monotonicity and the replenishment comparison ensure the output odds are at least 7/5 for every height. The full unanimous panel uses at most 8 · 8^(h/8) observed leaves at height h: each eight levels contribute exactly three binary splits.

## From one field to a simultaneous near-optimal spine

Use one side branch at each spine node of the binary host. The previous construction gives, after the last edge from the side subtree to the spine, at least R(7/5)=135/104>36/35. Starting with no side observations, reveal a subset of that panel one favorable leaf at a time. Each reveal changes the spine log-field by O(rho^h), for a side subtree of height h, by one-edge boundedness followed by contraction. Stop at the first crossing of log(36/35). The panel subsets on different side groups are disjoint. The whole history uses O(8^(n/8)) earlier leaves, since the geometric sum of the panels has the same base.

The conditional path fields obey x_(j+1)=f(x_j)+log(36/35)+O(rho^j) counted from the target end, so their distance from log z* is O((j+1)rho^j). The deviations sum, and log |f'| is Lipschitz on the bounded field interval. The resulting TV is therefore Theta(rho^n), not merely equal in exponential base. The history is realizable but needn't be likely. The sufficient read base is **8^(1/8)≈1.29684**, rather than 2. This is not a lower bound or a claim that period eight is optimal.

More generally, any periodic retained-degree word admitting an odds barrier z>1 under its full composition certifies a sparse panel: the growth base is the geometric mean of the degrees, and the smallest intermediate odds bound the usable side amplitude. The old integer obstruction survives at short collars, but the upper witness can fractionalize the growth rate by alternating integer levels, rather than trying to fractionalize the number of children at one vertex.
