# Arbitrary boundary defects: exact costs for two cutoff-eight tag triples

Fix the three nonnegative short tags, use zero target slack, and allow **any** nonnegative scalar starts for the r square-zero marks. The starts need not lie in one residue class, follow a saturated clock, or have a periodic tail. Two exact results in long-cutoff units are:
```
tags (1,19,50), all r≥7:
    B/D = 30r + 336 for r odd, or 30r + 351 for r even.
tags (5,52,58), all r≥10:
    B/D = 30r + 413.
```
The first proves arbitrary defects do not improve [the best two-phase example](https://github.com/eliottcassidy2000/math/commit/c942b44b6ef31edf889410bc3309053b9c4055d9) **at those tags**. The second improves [the +443 one-residue schedule](https://github.com/eliottcassidy2000/math/commit/442e867891dfbcc310f37f3f1ca8e776f584de56) by one start outside its residue class. This does not rule out a better triple of tags, different slack, or changing the tags with r.

## Exact one-dimensional finite-state problem

For a tag vector a, write T for the 20 top addresses of short degree ≤3, P for the 120 pure addresses of short degree ≤7, and D₀=max(T), F₀=max(P). A nonnegative start x is forbidden just when x=p−t≥0 for a pure address p and an address t in T. Two starts are incompatible precisely when their positive difference lies in the set of differences of T. These conditions are necessary in the common last weight window; they are sufficient in all windows because their address sets are subsets of those in the last window. If the largest start is x, place the length-B/D window at
```
v = max(F₀+1, x+D₀+1).
```
Thus exact optimization is equivalent to minimizing the last start for r.

A state, just after a start, records its own lag zero and all lags less than D₀ from the other retained starts. Larger lags are irrelevant to future collisions. Enumerate every internally compatible state. Advancing by g≥1 is legal when no g plus a stored lag belongs to the difference set; shift the lags by g, drop those ≥D₀ and insert zero. For g>D₀ the state resets to {0}.

The early forbidden starts are handled without any periodicity assumption: for each position x≤F₀ and state, keep a bit mask of all possible numbers of starts. Propagate each legal gap individually (a shorter gap might hit a blocked position), and include arbitrary long gaps via a pooled mask of sufficiently early starts. Seed the unblocked tail at the first legal position >F₀ of each transition. In particular, after a long reset the earliest such position is max(F₀+1,x+D₀+1). A later reset gives exactly the same state but a worse starting position and is unnecessary.

After the pure core, keep the **minimum last position** for each state and each exact number of starts. Earlier positions dominate later ones in the same state because the rest of the line has no individual exclusions. One step of this tail recursion is a fixed min-plus map on the whole vector, using the smallest legal gap for each state-to-state transition. Once external seeds have ended, an equality v_(r+2)=v_r+60 on the **entire** vector propagates forever. So the eventual formula is proved by exact equality of states, not by extrapolating a few matching end counts.

## Certified census and the useful defect

| Tags | States | Distinct tail arcs | Last seed count | Vector equality checked at counts |
|---|---:|---:|---:|---|
| (1,19,50) | 3,904 | 179,341 | 6 | 21 and 22 |
| (5,52,58) | 23,130 | 1,068,631 | 6 | 26 and 27 |

The intervening exact minima give the stated starting thresholds r=7 and r=10. On the second chart, the boundary modification is especially small: use the usual allowed starts in 28+30 Z_nonnegative after removing the nine pure-core conflicts, and also use **29**. It is allowed, has no forbidden difference with the retained progression, and improves the eventual cutoff by 30. This outlier is not a translation of a saturated clock: it sits in a different residue class modulo 15 from its bulk starts.

The broader question of a global second-order term after [the exact slope 30](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38) is still open.

## Replay

The code uses only compatible suffix states, a finite exact prefix, and integer min-plus updates.

```js

function audit(A,maxR){
 const words=h=>{const X=[];for(let x=0;x<=h;x++)for(let y=0;y<=h-x;y++)for(let z=0;z<=h-x-y;z++)X.push([x,y,z]);return X;};
 const val=(v)=>v.reduce((s,x,i)=>s+x*A[i],0);
 const P=words(7).map(val),T=words(3).map(val),D=Math.max(...T),F=Math.max(...P);
 if(new Set(P).size!==120)throw Error('core');
 const bad=Array(F+1).fill(false),diff=Array(D+2).fill(false);
 for(const x of P)for(const y of T)if(x>=y)bad[x-y]=true;
 for(const x of T)for(const y of T)diff[Math.abs(x-y)]=true;
 const states=[],index=new Map,key=x=>x.join();
 function make(S,X){
  index.set(key(S),states.length);states.push(S);
  for(let i=0;i<X.length;i++)make(S.concat(X[i]),X.slice(i+1).filter(y=>!diff[y-X[i]]));
 }
 make([0],Array.from({length:D-1},(_,i)=>i+1).filter(i=>!diff[i]));
 const raw=[],min=[];let edges=0;
 for(const S of states){
  const E=[],small=new Map;
  for(let g=1;g<=D+1;g++)if(!S.some(x=>diff[x+g])){
   const t=index.get(key([0,...S.map(x=>x+g).filter(x=>x<D)]));
   if(t===undefined)throw Error('state');
   E.push([g,t]);if(!small.has(t))small.set(t,g);
  }
  raw.push(E);min.push([...small].map(([t,g])=>[g,t]));edges+=small.size;
 }
 const pre=Array.from({length:F+1},()=>new Map),N=states.length;
 const I=999999999,post=Array.from({length:maxR+1},()=>new Int32Array(N).fill(I));
 post[1][0]=F+1;
 function seed(bits,t,j){
  for(let r=1;bits;bits>>>=1,r++)if(bits&1)post[r][t]=Math.min(post[r][t],j);
 }
 let old=0,lastSeed=1;
 for(let x=0;x<=F;x++){
  if(x>D)for(const v of pre[x-D-1].values())old|=v;
  if(bad[x])continue;
  if((old>>>30)!==0)throw Error('count overflow');
  pre[x].set(0,(pre[x].get(0)||0)|1|(old<<1));
  for(const [k,v] of pre[x]){
   for(const [g,t] of raw[k]){
    const y=x+g;if(y<=F){if(!bad[y])pre[y].set(t,(pre[y].get(t)||0)|(v<<1));}
    else seed(v<<1,t,y);
   }
   seed(v<<1,0,Math.max(F+1,x+D+1));
  }
 }
 for(let r=1;r<=maxR;r++)if(post[r].some(x=>x<I))lastSeed=r;
 const summary=[];let stable=null;
 for(let r=1;r<maxR;r++){
  const row=post[r],y=Math.min(...row);
  summary.push([r,y,y+D+1-30*r]);
  if(r>=lastSeed+2&&row.every((x,i)=>x===(post[r-2][i]===I?I:post[r-2][i]+60))){
   if(stable===r-1){stable=[r-1,r];break;}
   stable=r;
  }else stable=null;
  for(let i=0;i<N;i++)if(row[i]!==I)for(const [g,t] of min[i]){
   post[r+1][t]=Math.min(post[r+1][t],row[i]+g);
  }
 }
 return {A,N,edges,lastSeed,stable,last:summary};
}
const X=audit([1,19,50],40),Y=audit([5,52,58],40);
if(X.N!==3904||X.edges!==179341||X.lastSeed!==6||X.stable.join()!=="21,22"||
   X.last.some(([r,_,z])=>r>=7&&z!==(r%2?336:351)))throw Error("first bank");
if(Y.N!==23130||Y.edges!==1068631||Y.lastSeed!==6||Y.stable.join()!=="26,27"||
   Y.last.some(([r,_,z])=>r>=10&&z!==413))throw Error("second bank");
console.log({X,Y});

```
