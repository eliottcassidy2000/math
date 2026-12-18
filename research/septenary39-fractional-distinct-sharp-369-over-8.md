# The distinct Fano capacity bound 369/8 is fractionally sharp

The [seven-cell capacity certificate](https://github.com/eliottcassidy2000/math/blob/7cc686f9f3531dde1d3fedb1df72081b3cc97520/research/septenary39-distinct-scale-forty-and-universal-upper.md) shows that a distinct bank has scale at most 46 and that its natural fractional relaxation has scale at most 369/8. The relaxation in fact attains **369/8 exactly**. Here each permutation can be occupied fractionally up to one, and the entire marked transport table (not an orbit-averaged proxy for its constraints) is matched. Therefore an improved bound below 46 cannot come from the linear relaxation alone. This does not give any distinct bank at scale 46.

## Complementary-slackness certificate

Use the same seven-cell linear functional assigning each whole Fano orbit a signed integer score. At the optimum every strictly positive-score orbit must be occupied fully and every strictly negative-score orbit left empty. For the six zero-score orbits (representatives in the lexicographic convention of the earlier replay), use occupation fractions
```
1235476 : 75/96
1245637 : 48/96
1275463 :  6/96
1342756 : 37/96
1342765 : 76/96
1453276 : 18/96
```
With these fractions, the positive-score 17 orbits and this six-orbit list match all 1,225 target cells at scale 369/8. A direct exact check below multiplies the transport by 96. This result concerns the *upper* capacity frontier, unlike the [positive fractional scale-one realization](https://github.com/eliottcassidy2000/math/blob/61ff93c52c4bba67356eeb8409bfe53f514c1c5f/research/septenary39-fano-orbit-averaged-realization.md), where no upper occupation ceiling was needed.

## Replay

Use `all` and `desired` from the first replay of the seven-cell certificate, after constructing the orbit scores. Then:
```js
const zero={"1235476":75,"1245637":48,"1275463":6,"1342756":37,"1342765":76,"1453276":18};
const X=all.map(g=>g.w>0?96:g.w<0?0:zero[g.p]);
if(X.some(a=>!Number.isInteger(a)||a<0||a>96)||X.filter(x=>x===96).length!==17)
 throw Error("orbit occupation");
for(let i=0;i<1225;i++){
 const n=all.reduce((s,g,j)=>s+g.C[i]*X[j],0);
 if(n!==4428*desired[i])throw Error("fractional capacity "+i);
}
```

In particular the seven-cell dual is optimal even among arbitrary further linear combinations of marked transport constraints and individual row capacities. Separation of the integer problem at 46 would require an integrality argument, not another fractional linear score.
