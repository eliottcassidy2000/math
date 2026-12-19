# A 71-level sparse witness improves the read cost of the maximal asymmetric tilt

For the same binary channel p=1/10, q=1/8 as [Hardy's eight-level construction](https://github.com/eliottcassidy2000/math/blob/923b37ea464cff91e36bc5f632ea735dfac6ebb3/research/hardy-broadcast-period-eight-sparse-tilt-witness.md), an integer construction uses O(2^(26n/71)) previously read depth-n leaves to attain Θ(ρⁿ) influence on one actual favorable transcript. The read base is about 1.288951, compared with 2^(3/8)≈1.296840 for the earlier construction. [Heraclitus’s parallel 885-level certificate](https://github.com/eliottcassidy2000/math/blob/4edbf3c097d97657523e14f27a91ac65481ab175/research/heraclitus-broadcast-sparse-tilt-period885-certified.md) attains the slightly lower base 1.28886548; the advantage of the present certificate is its shorter period and the explicit balanced staircase. Both are sufficient witness budgets, not optimality claims or typical reconstruction results.

## Balanced retained levels and exact barrier

Take the 71-level word of retained degrees
```
k_i = 1 + floor(26(i+1)/71) − floor(26i/71),  0≤i<71.
```
There are 26 binary splits, with the others unary. Read from the boundary toward the root, starting at odds z₀=259/200. One retained level sends z to R(z)^k with R(z)=(5+35z)/(36+4z). Every partial composition stays above 113/100; the final one gives odds above z₀. The following is an exact lower-bound calculation rounded *down* on a fixed rational grid. Monotonicity makes all earlier roundings harmless.

```js
const D=10n**12n, z0=259n*D/200n;
let z=z0, lo=z, split=0;
for(let i=0;i<71;i++){
 const k=1+Math.floor(26*(i+1)/71)-Math.floor(26*i/71);
 const a=5n*D+35n*z,b=36n*D+4n*z;
 z=k===1?D*a/b:D*a*a/(b*b);
 split+=k-1;
 if(z<lo)lo=z;
}
if(split!==26||z!==1296609651108n||lo!==1139723140535n)throw Error("replay");
if(z<=z0||100n*lo<=113n*D)throw Error("barrier");
```

Start from a unanimous observed leaf at infinite odds and truncate repetitions of this word at whatever height the side subtree requires. The lower field bound holds at every height, with at most 2^26·2^(26h/71) observed leaves for height h. The free tilt requires side odds 36/35, and R(113/100)>36/35: the corresponding lower barrier for odds before the side edge is just 1121/1081. So a partial unanimous panel in each side group can be stopped as soon as it crosses 36/35. The change per newly included leaf is O(ρ^h), as in [Shannon's discrete interval mesh](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md). The groups are disjoint. Their total cost is O(2^(26n/71)), and the spine errors are summable by contraction, giving Θ(ρⁿ).

The balanced retained-level word is an exact discrete staircase: the number of binary splits in any two equal-length pieces differs by at most one. Compare the [old Wythoff staircase insertion](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) for that combinatorial shape, and the [integer branching lower obstruction](https://github.com/eliottcassidy2000/math/blob/ea7b2edf03a40732e4f2183c9a1c2d6517f879a3/research/tree-broadcast-integer-branching-price-for-worst-history-tilts.md) for why a continuous average cannot simply be installed as a fractional degree. The construction does not prove that balanced schedules, or even spherical schedules, are optimal.
