# The wheel through seven caps three-symbol fibers at two

Adding the 7 guard to the [exact 15-wheel doubling law](https://github.com/eliottcassidy2000/math/blob/e10e219d7b9c0f9d50ca500f1bdfa175302df49f/research/euler-gilbreath-three-symbol-exit-fibers-wheel15.md) stops repeated doubling altogether. For three-symbol half-gaps {1,2,3}, start above 7 and require all marked points to be coprime to 105. The largest span-pinned fiber at length n is **1 for n=1,2,19; 2 for 3≤n≤18; and zero for n≥20**. This is admissibility of marked sites, not actual consecutive-prime realization.

The shape records the positions of the 2s and the fixed odd prefix before the first 2, as in the earlier proof. Each subsequent block is therefore independent once its length is fixed; an interior block has exactly one 1, and the number in the terminal block (zero or one) is fixed by the span. The only doubled blocks are:
```
pre-2 residue 82: odd block length 2, exit 94, no next 2
pre-2 residue 97: odd block length 2, exit 4, with or without a next 2
```
There is no allowed internal transition from pre-2 residue 4. So a doubling starting at 97 can only be followed by a last block starting at 4, which is not doubled. The other doubling can only be terminal. This already proves an all-length bound of two.

The short finite census below proves attainment and the maximal lengths. It never needs to evaluate a difference triangle: the reversible fiber address is sufficient. Use a **fixed** starting residue in each key. Keeping just the ending residue would also work given the span, but preserving both makes the role of the start explicit. An empty layer cannot revive.
```js
const Q=105,ok=x=>x%3&&x%5&&x%7;
let M=new Map();
for(let r=1;r<Q;r++)if(ok(r))M.set(r+"/0/0/",[r,r,0,0,"",1]);
const counts=[];
for(let n=1;n<=20;n++){
 const U=new Map();
 for(const [r,s,x,w,pre,c] of M.values())for(let g=1;g<=3;g++){
  const t=(s+2*g)%Q;if(!ok(t))continue;
  const y=x+g,b=w|(g===2?1<<(n-1):0),a=!w&&g!==2?pre+g:pre;
  const key=[r,y,b,a].join("/"),z=U.get(key);
  if(z)z[5]+=c;else U.set(key,[r,t,y,b,a,c]);
 }
 M=U;let best=0;
 for(const row of M.values())best=Math.max(best,row[5]);
 counts.push(best);
}
if(counts.join()!==[1,1,...Array(16).fill(2),1,0].join())throw Error("fiber");
```
The transition behind the finite table is geometric: a block that lives on two paths mod 15 retains at most two paths mod 105, and mod 7 makes the only nonterminal double lead to a dead return. Compare the former seven-gap doubling with the new cutoff: this is an exact case in which adding one local sieve factor kills exponential ambiguity rather than merely lowering its growth rate.
