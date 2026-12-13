# Sharp boundary-one budgets for binary-driver Gilbreath transport

The [submask transport bound](https://github.com/eliottcassidy2000/math/commit/e5e732db07d57a93bf7cbc533ef6d8a76995f12a) is sufficient, not minimal. For height cap H and width r, let B(H,r) be the fewest ones in a binary right trace sufficient to force all r columns binary by the end, with arbitrary zero placement and arbitrary initial heights in [0,H]. The boundary height itself is prescribed and not included in r.

**Exact all-cap theorem at width 2:** B(H,2)=2(H−1). In particular the upper bound is independent of the total number of zeros. **Exact finite theorem:** at H=5,r=4 the sharp budget is 16, rather than the earlier sufficient 37. The all-one driver with initial (0,0,0,5) attains the lower bound: the penultimate column is 1 just at t=3 mod 4, and the far column needs four such ticks.

## Width two

Write a,b for the near and far heights. If a starts binary, it toggles at each boundary 1; among 2(H−1) boundary ones, at least H−1 see a=1, and zeros can only help the cooling of b. The lower witness is a=0,b=H with all-one driving; b first becomes binary at the 2(H−1)-st tick.

If a begins at A>=2, it first becomes 1 after A−1 boundary ones. On that warmup it descends by exactly one per boundary one. If b ever reflects across the fold at a (a>b before that tick), the inequality b<=a+1 holds right afterward and persists while a stays hot: for a>=2, |b−a|<=a when b<=a+1, and a decreases by at most one. On the exit tick this bounds b by 2. Then the next tick seeing a=1 cools it; at most one more boundary one is needed, for total at most A. If b never reflects during warmup, it has spent at least S=A+(A−1)+...+2, just on the ticks where the boundary is one. Its residual value is <=H−S. As a now starts at 1, the next 2(b−1)−1 boundary ones suffice for b>=2. The total is at most 2(H−1) in all cases.

## Exact weighted-state closure at any finite width

Delete the absorbing binary states of the finite height cube. For each remaining state and each binary driver bit, include its deterministic transition if the destination remains nonbinary; give it the weight of the bit. Any state may start. The largest weight of any walk is one below the desired budget. No positive-weight cycle is possible, since repeating it contradicts the earlier submask transport theorem. Thus the longest-walk prices can be computed by initialized-zero max-plus relaxation until stable, or by collapsing zero-weight strongly connected components. The terminal price is independent of how long the zero stretches can be.

Rows in the table are widths r; columns are caps H=2,3,4,5,6,7,8.

| r | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
|1|1|2|3|4|5|6|7|
|2|2|4|6|8|10|12|14|
|3|3|6|7|9|11|13|15|
|4|4|8|12|16|20|24|28|
|5|5|10|13|17|21|25|29|
|6|6|12|14|19|22|26|30|

This can tighten a certificate after a marked prime boundary has actually been shown binary over a window. It does not prove or infer that hypothesis.

```js
function exact(H,r){
 const a=H+1,S=a**r,place=Array.from({length:r},(_,i)=>a**i);
 const good=new Uint8Array(S), q0=new Int32Array(S),q1=new Int32Array(S);
 for(let s=0;s<S;s++){
  let x=place.map(p=>Math.floor(s/p)%a);
  good[s]=x.every(v=>v<2); 
  for(let b=0;b<2;b++){let t=0;
   for(let i=0;i<r;i++)t+=Math.abs(x[i]-(i?x[i-1]:b))*place[i];
   (b?q1:q0)[s]=t;
  }
 }
 const best=new Int32Array(S); let sweeps=0;
 for(;;){
  let diff=false;
  for(let s=0;s<S;s++)if(!good[s]){
   let j=q0[s],k=q1[s],w=best[s];
   if(!good[j]&&best[j]<w){best[j]=w;diff=true;}
   if(!good[k]&&best[k]<w+1){best[k]=w+1;diff=true;}
  }
  sweeps++;if(!diff)break;if(sweeps>S)throw Error("unexpected positive cycle");
 }
 let m=0;for(let s=0;s<S;s++)if(!good[s])m=Math.max(m,best[s]);return [m+1,sweeps];
}
for(let r=1;r<=6;r++) console.log(r,Array.from({length:7},(_,i)=>exact(i+2,r)[0]));
```
