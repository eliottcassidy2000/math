# Adding wheel primes moves the locality cutoff but does not remove it

The [two-phase overlap argument](https://github.com/eliottcassidy2000/math/blob/c8ee871bb2c8233ac0891cb5b3f00e6f9c5486df/research/gilbreath-mod15-wheel-sharp-half-gap-locality-threshold.md) applies to every squarefree wheel. With positive integer half-gaps at most H, here are exact maximum lengths of minimally inadmissible words at the largest finite-width caps:

| Wheel | H | Exact width |
|---|---:|---:|
| 3·5·7 | 3 | 17 |
| 3·5·7 | 4 | 27 |
| 3·5·7 | 5 | 41 |
| 3·5·7·11 | 5 | 203 |
| 3·5·7·11 | 6 | 347 |

The first cap with **no finite width** is **6** for the 105 wheel and **7** for the 1155 wheel. At lower caps the overlap bound gives finite width, even where the table does not claim its precise value. These are thresholds for the stated prime-wheel constraints, not for consecutive primes.

## Replay and why the search is exact

For every nonzero phase difference e, list the overlap of the unit residues with their translate by −e. Let Z_e be its sequence of cyclic gaps. Compute min_e max Z_e, which is 6 or 7 here. For any smaller H the longest cyclic run L of overlap gaps ≤H, maximized over e, bounds the middle of every minimally forbidden word by L. Add two boundary gaps. There is no need to search all words of length 347. To attain that bound, try the longest overlap runs as middles and all pairs of one-step boundary gaps.

At the threshold, choose a full overlap circuit as the middle v, and find one-gap ends a,b for which a v b is minimally inadmissible. In each case v goes once around the whole wheel (36 gaps on 105, 432 gaps on 1155). Since its total displacement is one wheel period, repeating v does not change the allowed initial phases of either v itself or a followed by v. Therefore **a v^k b** is minimally inadmissible for every k≥1. In the first wheel the replay finds phase difference 21 with ends 2,4; in the second it finds difference 105 with ends 2,3.

```js
function wheel(M){
const gcd=(a,b)=>b?gcd(b,a%b):a, U=Array.from({length:M},(_,i)=>i).filter(x=>gcd(x,M)===1),S=new Set(U);
const A=Array.from({length:M-1},(_,i)=>{let e=i+1,F=U.filter(x=>S.has((x+e)%M));return [e,F,F.map((x,j)=>(F[(j+1)%F.length]-x+M)%M||M)];});
const min=Math.min(...A.map(([e,F,G])=>Math.max(...G)));
function phases(W){let phases=U, d=0;for(let x of W){d=(d+x)%M;phases=phases.filter(a=>S.has((a+d)%M));if(!phases.length)break;}return phases;}
const bad=(W)=>!phases(W).length&&phases(W.slice(1)).length&&phases(W.slice(0,-1)).length;
let table=[];
for(let H=1;H<=min;H++){
 let L=0, runs=[],witness=null;
 if(H<min){for(let [e,F,G] of A)for(let j=0;j<G.length;j++){let k=0;while(G[(j+k)%G.length]<=H)k++;if(k>L){L=k;runs=[];}if(k===L)runs.push([e,F[j],Array.from({length:k},(_,i)=>G[(i+j)%G.length])]);}}
 else for(let [e,F,G] of A)if(Math.max(...G)<=H)for(let j=0;j<G.length;j++)runs.push([e,F[j],G.slice(j).concat(G.slice(0,j))]);
 for(let [e,x,v] of runs){
  for(let a=1;a<=H&&!witness;a++)for(let b=1;b<=H&&!witness;b++){
   const w=[a,...v,b];
   if(bad(w))witness=[e,x,a,v,b,phases(w.slice(0,-1)),phases(w.slice(1))];
  }
  if(witness)break;
 }
 table.push([H,L,runs.length,witness]);
}
return [M,min,table];}
const r=[wheel(105),wheel(1155)];
const widths=[[0,0,17,27,41],[0,0,0,0,203,347]];
for(let i=0;i<2;i++){
 const [M,cut,T]=r[i];
 if(cut!==6+i)throw Error("threshold");
 for(const [H,L,count,W] of T){
   if(H<cut&&widths[i][H-1]&&(!W||L+2!==widths[i][H-1]))throw Error("sharp width");
   if(H===cut&&(!W||W[3].reduce((a,b)=>a+b,0)!==M))throw Error("pumping circuit");
 }
}
```

This certification is different from a [streaming or compositional state count](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md): a small phase register may decide every word even when no bounded window can.
