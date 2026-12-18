# Two adjacent comparison lies: sharp width 342 through thirty million

**PROVED** signed-run formula; **FINITE-EXACT** prime scan. This extends the [one-lie 331-cut](https://github.com/eliottcassidy2000/math/blob/d8d7ee770a15899b552bc67e239d55fdbedfcdf3/research/fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md) built on the [shifted zero-run decoder](https://github.com/eliottcassidy2000/math/blob/1fadd3b9beef6b73997e6b3fb17fbab4301a640d/research/erdos-gilbreath-dyadic-erasure-reserve-shifted-zero-runs.md). Keeping sixteen unknown latest phases, allow two arbitrary wrong reported adjacent XORs. The exact sharp width is 342 for odd-prime indices m≥342 through 30,000,000, using 326 adjacent comparisons. The integer drivers of Gilbreath are not certified by this parity count.

## Same lane: an excursion, not two independent suffixes

For each lane let P_i be the prefix sums of its integrated signs and S its total. A single wrong comparison complements a suffix, up to the free full complement, so compute the greatest absolute signed sum A_1=max_i|S−2P_i|. Two wrong comparisons in the same lane flip one interval; thus compute A_2=max_(i≤j)|S−2(P_j−P_i)|. Permit cuts at either endpoint and empty cuts to include the smaller error budgets. Maintain the most positive and negative excursions P_j−P_i by comparing each new prefix with the running min/max. The two losses are E_1=(A_1−|S|)/2 and E_2=(A_2−|S|)/2. Thus the exact worst reserve is
```
B_2 = B − max( max_j E_2(j),  sum of the two largest E_1(j) ).
```
The alternatives allocate both errors to one lane or one each to two lanes. Either optimum is attained by the indicated errors and independent lane complements. In particular doubling the one-error loss is not the exact decoder.

At p=24,506,359 and p=27,801,841 the required budget is 104. Their width-341 reserves are both 103; the width-342 reserves are both 104. For 342, raw reserves are 112 and 113, the two-different-lanes losses 8 and 9, and the same-lane losses 6 and 7. These are the only equality endpoints at width 342 in the claimed scan. At q=336 there are five failures even though the one-lie critical endpoint already pays 104 there. The width-341 result rules out all smaller uniform widths: on a single tape the reserve cannot drop when appending one more row, since any compatible later word restricts to a compatible earlier word with no additional errors.

## Exact fixed-bank variant

If instead the goal is to recover the actual reserve threshold despite two lies for *every* possible lane tape, simple same-lane pair graphs must have edge connectivity at least five. This repeats the [threshold cut witness](https://github.com/eliottcassidy2000/math/blob/d8d7ee770a15899b552bc67e239d55fdbedfcdf3/research/fermat-gilbreath-exact-322-cut-one-lie-signed-run-and-cubic-comparison-graph.md#2-exact-fixed-bank-threshold-complexity-with-a-lying-pair-query): any nontrivial cut can straddle any globally nontrivial threshold after choosing the other lane budgets, and answer distance at most four admits a transcript with at most two lies from either side. Conversely cut size at least five suffices even to reconstruct the lane up to complement. A lane of size n≥6 needs exactly ceil(5n/2) distinct pairs. Start with the cyclic square graph (distance-one and distance-two edges). Its only cuts of size at most four are singleton cuts and their complements: a contiguous proper shore of size between 2 and n−2 has two distance-one and four distance-two crossings; a noncontiguous shore has at least four distance-one crossings and has some distance-two crossing unless it alternates, in which case it already has n distance-one crossings. Add antipodal pairs for n even. For n=2m+1 odd add pairs (i,i+m) for i=0,…,m in cyclic coordinates; they cover every vertex and use no old edge. All singleton cuts now have size at least five, achieving the degree bound. This gives 860 comparisons at width 342 with its ten 21-site and six 22-site lanes; this larger bank answers a different, exact recovery question.

## Replay

The scan's coarse skip subtracts twice the largest possible single-lane minority count; this is a valid lower bound even if both errors use the same lane. The exact test recomputes 3,353 endpoints and skips 1,854,163 with strictly positive margin. The two equality/failure endpoints were independently checked using the direct submask formula for each row and all pairs of split indices in a lane.

```js
function scan(X=30000000,Q=342){
 const c=new Uint8Array(X+1),p=[],L=16;
 for(let n=3;n<=X;n+=2)if(!c[n]){p.push(n);if(n*n<=X)for(let k=n*n;k<=X;k+=2*n)c[k]=1;}
 const w=Uint8Array.from(p,n=>(n>>1)&1);
 for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];
 const row=new Uint8Array(Q),s=new Int16Array(L);
 let cap=0,min=Infinity,exact=0,screened=0,crit=[],bad=[];
 for(let m=0;m<p.length;m++){
  if(m)cap=Math.max(cap,(p[m]-p[m-1])/2);
  let x=w[m];s.fill(0);
  for(let r=0;r<Q;r++){let z=row[r];row[r]=x;s[r&15]+=1-2*x;x^=z;}
  if(m<Q)continue;
  let need=Math.max(cap,m+1<p.length?(p[m+1]-p[m])/2:0)-1;
  let abs=0;for(let j=0;j<L;j++)abs+=Math.abs(s[j]);
  let B=(Q-abs)/2, coarse=2*Math.floor(Math.ceil(Q/L)/2);
  if(B-coarse>need){screened++;continue;}
  exact++;let most=0,next=0,two=0;
  for(let j=0;j<L;j++){
    let i=0,lo=0,hi=0,dm=0,dp=0;
    for(let r=j;r<Q;r+=L){i+=1-2*row[r];dm=Math.min(dm,i-hi);dp=Math.max(dp,i-lo);lo=Math.min(i,lo);hi=Math.max(i,hi);}
    let a=Math.abs(i),l=(Math.max(Math.abs(i-2*lo),Math.abs(i-2*hi))-a)/2,
        k=(Math.max(Math.abs(i-2*dm),Math.abs(i-2*dp))-a)/2;
    if(l>=most){next=most;most=l;}else if(l>next)next=l;two=Math.max(two,k);
  }
  let b=B-Math.max(most+next,two), report=[p[m],need,B,b,most+next,two];
  if(b===need)crit.push(report);if(b<need)bad.push(report);min=Math.min(min,b-need);
 }
 return {primeCount:p.length,screened,exact,min,crit,bad};
}
const r=scan();
if(JSON.stringify(r)!==JSON.stringify({primeCount:1857858,screened:1854163,exact:3353,min:0,crit:[[24506359,104,112,104,8,6],[27801841,104,113,104,9,7]],bad:[]}))throw Error("two-lie cut");
```
