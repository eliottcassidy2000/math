# The actual prime-2 safe interval through 200 million

This extends the [32,000-edge reverse-fold interval test](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_top_safe_interval_and_last_dominant_driver_20261214.md), not the numerical range of Gilbreath verification itself. For every append of a genuine consecutive-prime half-gap through prime **199,999,991**, the entire safe entrance set is **[0,1+S]**, where S is the sum of integer controls on the previous right edge, and the actual next half-gap is in that interval. This checks 11,078,935 actual half-gaps including the initial gap (the first empty control word has safe interval [0,1]). It checks the stronger full entrance interval, not just the single actual append.

For an ordered control prefix c_0,…,c_r, keep
```
B_r = max_(0≤i≤r) (c_i−Σ_(i<j≤r) c_j),
B_r = max(c_r,B_(r−1)−c_r).
```
A value B≤1 at the full edge is precisely absence of a dominant driver. Once an entire row is binary, every deeper row is binary, and any right edge with B≤1 remains certified regardless of its remaining length. The append upper bound also only improves as more nonnegative controls are read. This allows a whole contiguous prefix check in O(number of gaps × inspected depth), without computing every right-edge entry separately.

The all-binary row first occurs at **238**, agreeing with the [earlier integer-row census](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md). Exactly two old edges still have B=2 in the partial calculation at that row, those ending at **191,913,853** and **191,913,899**. The latter gets its next unit at depth 240; the former needs depth **241**. No longer read is needed. Their next half-gaps are 9 and 7, respectively, already far below the truncated upper boundaries at row 238. The distinction is that a binary row alone does not retrospectively settle dominance of an earlier driver: these two terminal binary ones do.

## Wider arithmetic consequence of the permanent anchor

The [permanent parity-budget theorem](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md), with the [shorter alignment witness](https://github.com/eliottcassidy2000/math/blob/015e2d2d4bd8c867d9b690fabcc852d1818290d1/research/gilbreath-prime2-sliding-pascal-rank-anchor.md), guarantees total right-edge charge at least 2048. In the entire range through 4·10^18 the [Oliveira e Silva–Herzog–Pardi consecutive-gap census](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf) gives half-gaps at most 738; hence all control heights there are at most 738, since absolute differences of nonnegative numbers preserve an upper cap. After the anchor, the upper entrance constraint is therefore automatic throughout that range, and no reverse-fold entrance hole there can arise from any driver at depth ≤1310. These conclusions follow from the old gap census and the new rank certificate, without reading the actual right edges at those later endpoints. They do not assert that no later-depth holes occur. Separately, the [Steph Prime finite wall certificate](https://github.com/sudodotslashsteph/gilbreaths-wall-finite-proof-lean) reports the wall itself through that range from its computational inputs and a Lean-checked implication. A wall certificate alone does not imply the stronger complete interval property above.

## Exact replay of the 200-million interval check

```js
function scanGil(X, limit=1024) {
 const z=new Uint8Array((X>>4)+1);const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 let n=0,last=3,maxG=0;
 const a0=new Uint16Array(Math.ceil(X/(Math.log(X)-2)));
 for(let p=5;p<=X;p+=2)if(!mark(p)){const g=(p-last)>>1;if(g>maxG)maxG=g;a0[n++]=g;last=p;}
 const a=a0.slice(0,n), b=new Uint16Array(n),S=new Uint16Array(n);
 let allBinary=-1,done=-1,first=null,fixed={dom:0,gap:0,apex:0},bad=[null,null],minMargin=Infinity,maxD=0,margin1000=Infinity;
 for(let r=0;r<Math.min(limit,n);r++){
   let high=a[r];
   for(let i=n-1;i>=r;i--){
      const x=a[i];if(x>high)high=x;
      b[i]=Math.max(x,b[i]-x);
      S[i]=Math.min(65535,S[i]+x);
      if(i>r)a[i]=Math.abs(x-a[i-1]);
   }
   if(a[r]>1){fixed.apex++;if(!first)first=[r,a[r]]}
   if(r<n-1) {
      if(b[r]>1){fixed.dom++;if(bad[0]===null)bad[0]=r;}
      if(a0[r+1]>S[r]+1){fixed.gap++;if(bad[1]===null)bad[1]=r;}
      minMargin=Math.min(minMargin,S[r]+1-a0[r+1]);maxD=Math.max(maxD,b[r]);
   }
   if(high<=1&&allBinary<0)allBinary=r;
   if(allBinary>=0){
      let dom=0,gap=0,minM=Infinity,minLate=Infinity,maxB=0,cand=[];
      for(let i=r+1;i<n-1;i++){
       if(b[i]>1)dom++;if(a0[i+1]>S[i]+1)gap++;
       if((b[i]>1||a0[i+1]>S[i]+1)&&cand.length<5)cand.push([i,b[i],S[i],a0[i+1]]);
       const m=S[i]+1-a0[i+1];if(m<minM)minM=m;if(i>=1000&&m<minLate)minLate=m;
       if(b[i]>maxB)maxB=b[i];
      }
      if(!dom&&!gap){done=r;minMargin=Math.min(minM,minMargin);margin1000=minLate;maxD=Math.max(maxB,maxD);break;}
      if(r===allBinary||r===limit-1)text({r,dom,gap,cand,minM});
   }
 }
 return {X,n,last,maxG,allBinary,done,first,fixed,bad,minMargin,margin1000,maxD};
}
const r=scanGil(200000000,350);
if(r.n!==11078935||r.last!==199999991||r.allBinary!==238||r.done!==241||
   r.fixed.dom||r.fixed.gap||r.fixed.apex||r.first!==null)throw Error(JSON.stringify(r));
console.log(r);
```

The three transfers were the [opposite Young staircase](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md), the [Collatz first-hit carry budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42e/research/collatz-first-hit-endpoint-budget-local-law.md), and the [marked Chebyshev margin checks](https://github.com/eliottcassidy2000/math/commit/af7044b522db730c081e7cc0aca7ec821872a108). The work remains aimed at the actual prime-2 leading column. Neither this finite entrance test nor the more extensive published finite wall certificate is an all-depth proof.
