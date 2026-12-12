# A full-bundle threshold and exact one-/two-site fixed banks for winding-ring readout

This extends the long-burst fixed-ring calculations of [Fermat](https://github.com/eliottcassidy2000/math/commit/108227bc2ad1cc9e51a78f725c07103cb98db173) and [the residue-credit proof](https://github.com/eliottcassidy2000/math/commit/d8215718a0f0d158cddacc1be1ef35306a58994d) in the other direction, to bursts of length b at most one lane. Use B bundles of m columns, L=Bm, and period 4L. The two pairs of each column project to points separated by L on the circle of length 2L. Bundle a consists of column positions congruent to a modulo B. A bank is fixed before the burst location is known. Distances refer to the winding-sector bit, not prime occurrence or the older six-hub code.

All budgets below are in **complete pairs**, so multiply by two for physical probes. Remove incomplete pairs and unusable bundles before optimizing. A full bundle reads two pairs per column; a usable partial bundle has k≥1 weak columns (exactly one chosen pair) and cost 2m−k.

| Burst length | Distance d | Exact pair budget |
| --- | --- | --- |
| b=1 | 1≤d≤2B−1 | m(d+1) |
| b=2, B≥2 | 1≤d≤B−1 | m(d+1), plus 1 iff d=B−1, B odd, and m even |
| b=2, B≥2 | B≤d≤2B−2 | m(d+2) |
| B≤b≤L | 1≤d≤B | 2md; every minimum bank uses only full bundles |

Distances above the relevant maximum are impossible. The fourth row agrees with the overlapping first or second row when B is 1 or 2. On the literal eight-hub, four-column board, to correct one error (d=3) the fixed costs at bursts 1 and 2 are both **32 probes**; every burst of 8–32 costs **48**. At 33 it goes to 64 by the long-burst theorem. No assertion is made here for lengths 3–7 on that board.

## Why B erased sites force all minimum banks to be full

If B≤b≤L, each bundle is touched (at least one column loses a pair), so a full bundle guarantees exactly one contribution. A partial bundle contributes iff the burst misses all k weak points. Their gaps on the start circle are multiples of B. The number of starts hitting at least one weak point is the sum of the gaps truncated at b, hence at least b+B(k−1): if any gap reaches b, count it and B for each other gap; otherwise the sum is 2L. Consequently the average contribution of a partial bundle is at most
```
1 - (b+B(k-1))/(2L) <= (2m-k)/(2m).
```
The bound is strict if b>B. A full bundle contributes exactly its pair cost divided by 2m. To guarantee d requires cost at least 2md, and d full bundles attain it.

At b=B the mean bound is equality for every usable bundle. A bank of cost 2md can only succeed if its distance is *constant* over all starts. The excluded starts for one partial bundle are disjoint intervals of length B before its weak points; all changes in its exclusion indicator occur in the same residue modulo B. Two distinct bundles change in distinct residues, while a full bundle never changes. Each partial indicator is nonconstant since 1≤k≤m<2m. Thus its changes cannot be canceled and no partial bundle belongs to a minimum.

## Why the first two sites behave differently

For b≤B each bundle is touched in at most one pair by the projected erased interval. Relative to the no-erasure score W=2F+P, with F full and P usable partial, the loss is the number of *vulnerable points* in that interval: all the points of a full bundle, and only the weak points of a partial bundle. The pair cost is at least mW, with equality if each partial bundle has just one pair in every column.

For b=1 the maximum loss of any nonempty bank is exactly one. Choose W=d+1 using full bundles and all-weak partial bundles as needed. This attains the lower bound.

For b=2 and B≥2 the maximum loss is one or two. Keeping it at one means that the vulnerable points are an independent set on the start cycle. A full bundle must have empty residues on both sides: every nonempty neighbor has a vulnerable point adjacent to one of its points. If F>0, counting from full to empty residues gives at least F empty residues, so W≤B. Equality would force every empty residue to have both neighbors full, and all full residues to have both neighbors empty. Thus, if B is odd and W=B, all bundles must be partial. The same upper bound W≤B is immediate when there are no full bundles. Therefore for d≥B the loss-one option is impossible, and picking W=d+2 costs m(d+2) and survives loss two.

For d≤B−2, choose d+1 partial residues and leave at least one empty. On each resulting path choose a weak-point pattern (one point per antipodal pair) in the first residue, then the complementary pattern in the next, in physical phase order. This produces no adjacency and costs m(d+1). At d=B−1 and even B, use alternating full and empty bundles for the same cost mB. At d=B−1 and odd B, take all bundles partial. The only independent sets of size L in the 2L-cycle are its even and odd classes. Either gives one point per antipodal pair if m is odd, since then L is odd. If m is even they both fail the antipodal requirement. Instead use even positions in the first half and odd positions in the second half, and delete the one point needed to break the wrap conflict. The missing weak point becomes a double-read column (one extra pair). Any bank with W>B would cost at least m(B+1), so this one extra pair is sharp.

## Archive transfers and replay

- [The one-column long-burst exception](https://github.com/eliottcassidy2000/math/commit/d8215718a0f0d158cddacc1be1ef35306a58994d) uses intervals for the chosen pair points. Here the gap sum runs in the other direction, counting hits rather than surviving starts.
- [The six-hub short-burst obstruction](https://github.com/eliottcassidy2000/math/commit/84cfcc622767cf5f26416b4c338ced894b602a2f) suggested paying for one promotion when alternation contradicts the antipode. Here the promotion occurs exactly when B is odd, m even, and d=B−1, in the ring-bit model only.
- [The eight-hub minimum menus](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03) distinguish fixed and precompiled readouts. Here a single fixed bank at b=B is already forced to use whole bundles even though mean efficiency alone does not rule out partial ones.

The replay enumerates every bank on nine small boards, checking 198 formula entries and the full-bundle uniqueness statement.

```js
console.log((() => {
function audit(B,m){
 const L=B*m,H=2*L,N=4*L, min=Array.from({length:L},()=>Array(2*B+1).fill(Infinity));
 const count=Array.from({length:L},()=>Array(2*B+1).fill(0));
 for(let mask=0;mask<2**H;mask++){
   let cost=0,full=0, a=Array(B).fill(2);
   for(let j=0;j<L;j++){
    const q=(mask>>>j&1)+(mask>>>(j+L)&1);
    cost+=q;a[j%B]=Math.min(a[j%B],q);
   }
   for(const x of a)full+=x===2;
   for(let b=1;b<=L;b++){
    let d=2*B;
    for(let s=0;s<H;s++){
     const row=Array(B).fill(2);
     for(let j=0;j<L;j++) {
      const survives=i=>(i-s+H)%H>=b;
      const k=(mask>>>j&1)*Number(survives(j))+(mask>>>(j+L)&1)*Number(survives(j+L));
      row[j%B]=Math.min(row[j%B],k);
     }
     d=Math.min(d,row.reduce((x,y)=>x+y,0));
     if(d===0)break;
    }
    for(let k=1;k<=d;k++) {
     if(cost<min[b-1][k]){min[b-1][k]=cost;count[b-1][k]=full===k?0:1;}
     else if(cost===min[b-1][k]&&full!==k)count[b-1][k]++;
    }
   }
 }
 let checks=0;
 for(let b=1;b<=L;b++)for(let d=1;d<=2*B;d++){
  const guess=b===1?(d<2*B?m*(d+1):Infinity):b===2&&B>=2?(d>B-1?(d<=2*B-2?m*(d+2):Infinity):m*(d+1)+Number(d===B-1&&B%2===1&&m%2===0)): b>=B?(d<=B?2*m*d:Infinity):null;
  if(guess!==null&&min[b-1][d]!==guess)throw Error([B,m,b,d,guess,min[b-1][d]]);
  if(b>=B&&d<=B&&count[b-1][d])throw Error("nonfull optimum");
  if(guess!==null)checks++;
 }
 return checks;
}
return [[2,1],[2,2],[2,3],[3,1],[3,2],[4,1],[5,1],[6,1],[1,3]].map(([B,m])=>[B,m,audit(B,m)]);
})());
```
