# No pure Petersen strip bank through 34 wraps at large orders

2026-12-16. I reran the [exact rooted strip-sweep exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) at two more caps, with physical single-strip support of size exactly two required for every Petersen edge. The results (including ordered hexagon symmetries) are:

| Cap W | First-neighbor states | Compatible pair-overlap placements | Surviving pure-edge placements |
|---|---:|---:|---:|
| 33 | 84 | 372 | 0 |
| 34 | 92 | 1480 | 0 |

Thus a pure literal bank would need at least 35 wraps at sufficiently large orders, on either rail. This is compatible with the [33-wrap physical bank with one triple](https://github.com/eliottcassidy2000/math/blob/af29d22d96e9acf78d2d4d9e682bbd77e9bac2b3/research/collatz-literal-petersen-one-triple-at-33-wraps.md); it does not forbid that bank or the use of calibrated hyperedges. The relaxed test permits real-valued products, so failure implies failure for integer square-cell products.

## An explicit large-order cutoff

For W=34 an adequate cutoff in this relaxation is M>1,298,180,934,528, where M is the least smaller order. This is conservative, not an optimized finite cutoff. To see it, start from the depth-two rational construction in the [rooted phase sieve](https://github.com/eliottcassidy2000/math/blob/cf9a3ceafcfa4adf5f80ee331c2bffc401477068/research/collatz-petersen-wrap-bound-rational-phase-sieve.md). Along an overlap the error in the cross multiplication is less than 12W; propagating offsets over a root path of length at most two gives labels m_i=phi_i M+delta_i with denominators in phi_i at most W² and |delta_i|<=D=12W(W+1). Any nonzero rational slope difference between two strips has absolute value at least W^(-4). At product levels in those strips the total offset difference is less than 2WD+12W. Thus
```
M > W^4(2WD+12W)
```
separates all different slopes and in particular forces matched slopes on every required edge. The same bound forces phi_i>=1 because m_i>=M, and rules out slopes above W+1 below the allowed product cap. Once slopes are matched, normalized offsets delta_i/phi_i differ by less than 12 on each adjacent pair. Since diameter is two, equal coefficients at different vertices would give orders less than 24(W+1)<1536 apart, impossible in the specified integer progression. These observations make the asymptotic sieve hypotheses explicit through W=34.

## Replay

Use the JavaScript block in the pinned exact strip-sweep note above, with the existing call to physical(a,W) and its reflected mate unchanged. Replace the final loop by the following so that the global tally is reset between caps:
```js
for (const [w,vExpected,nExpected] of [[33,84,372],[34,92,1480]]) {
  total=0; out=[];
  const [v,n,m]=go(w);
  if(v!==vExpected||n!==nExpected||m.some(row=>row.some(Boolean)))
    throw Error(JSON.stringify([w,v,n,m]));
  console.log(w,v,n);
}
```
The positive-rail check alone gives the listed counts with no survivors. The phase reflection sends each offset interval to its mirror about the common slope-dependent center, preserving every support size and incidence; the two-rail call in the original code checks that equivalence directly. No first passing cap is asserted.
