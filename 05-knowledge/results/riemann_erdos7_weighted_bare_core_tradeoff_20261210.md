# Bare-core constraints in the weighted Erdős #7 secondary projection

December 10, 2026. Combine [the weighted secondary-family screen](https://github.com/eliottcassidy2000/math/commit/3406b0034a2988d3cfc6b78a575ead0d64042367) with [bare-sensitive chart compression](riemann_erdos7_chart_collision_compression_20261210.md). The resulting screen distinguishes cores that actually have a live bare original from those that do not. For an exceptional five-label ternary leaf:

| Pattern | At the minimum number of colliding cores, bare originals needed | Minimum colliding cores if no original is bare |
|---|---|---:|
| (5,5,7,7,q), nonsmooth q | all three of three | 5 |
| (5,5,7,7,q), smooth q | at least two of four | 7 |
| (5,5,7,35,35) | at least four of five | 14 |

Here a core d is bare if the original cofactor d itself occurs, not just 5^a7^b d. The table counts distinct projected cores with collisions between different originals. It imposes no cap on the 5- or 7-adic depths.

## Weighted combination

For each colliding core d, use h_d=(k_d−1)_+ for the count k_d of distinct original rectangular cylinders present on the chart. Keep only one of the two rectangles of a nonsmooth q if they differ (the other can cost at most one label). If they agree, allow one same-original extra. Either way every projected extra on a chart is bounded by h_d plus at most one extra at the projected core of q. For all other cores there are no original repeats in these exceptional patterns outside the smooth moduli. A core with no cross-original collision gives h_d=0 throughout the uncovered charts.

The weighted projection makes the sum of caps payable by extras exceed 9837/10000 on every uncovered chart. By chart compression, if the uncovered event has mass at least u, the conditional mean of h_d is at most C for a bare core and C−1 for a nonbare one, where

    C = (1241/5880)/(307/4200)  in the q case,
    C = (9/35)/(19/168)        in the 35,35 case.

This uses the integer stop-loss thresholds (2,1) in the first case and (1,0) in the second; for larger uncovered mass the mean bound only improves. The q case pays a bonus at most 10/77 if q is nonsmooth and zero otherwise. Thus the following strict test is necessary:

    C ∑_(bare d) w(d) + (C−1) ∑_(nonbare d) w(d) + bonus > 9837/10000.

For generic counts n cores and b bare, the left side is maximized as a relaxation by taking the n most generous distinct caps and making the first b bare. For all entries needed in the table the largest caps are the prime caps in increasing prime order. Indeed each composite cap is at most (10/77)², using a factor at most 10/77 for each prime factor with multiplicity. This is below the cap on the largest prime used, 61. The same test can also be applied to a proposed non-optimal list of specific cores.

## Exact arithmetic check

```js
const F=(n,d=1)=>[BigInt(n),BigInt(d)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d];
const cmp=([a,b],[c,d])=>a*d-c*b;
const cs=[F(1241*4200,5880*307),F(1241*4200,5880*307),F(9*168,35*19)];
const bonus=[F(10,77),F(0),F(0)], target=F(9837,10000);
const P=[11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const w=p=>p<25?F(10,7*p):F(100,67*p);
if(cmp(mul(w(11),w(11)),w(61))>=0)throw Error("composite ordering");
function score(i,n,b){
 let s=bonus[i];
 for(let j=0;j<n;j++)s=add(s,mul(w(P[j]),j<b?cs[i]:add(cs[i],F(-1))));
 return s;
}
for(const [i,n,b,noBare] of [[0,3,3,5],[1,4,2,7],[2,5,4,14]]){
 for(const [k,m] of [[n-1,n-1],[n,b-1],[noBare-1,0]])
   if(cmp(score(i,k,m),target)>=0)throw Error("exclusion");
 for(const [k,m] of [[n,b],[noBare,0]])
   if(cmp(score(i,k,m),target)<=0)throw Error("not sharp for the relaxation");
}
```

The passing checks certify sharpness for this numerical relaxation only, not existence of a cover or an exceptional leaf.
