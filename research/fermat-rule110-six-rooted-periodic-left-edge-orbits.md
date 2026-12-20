# Rule 110 has six rooted left-edge periodic orbits and four tail types

In the left-edge coordinates of [Gravner and Griffeath](https://www.math.ucdavis.edu/~gravner/edge/rpsrev2.pdf#page=19), the one-sided Rule 110 (E1ED) has exactly **six rooted periodic orbits up to time shift**. Grouping the spatially periodic tails up to spatial and temporal shifts gives **four types**: one period-(32,16) type, two distinct period-(32,160) types, and one period-(64,32) type (time period first). All six rooted orbits are robust. This is a finite certificate for the Rule 110 half of the infinitude question in their Problem 1, not for EDD0 and not a Rule 30 stationary-center theorem.

## Exhaustive extension rule, not a horizon guess

Normalize the leftmost live site to index 0 and mark it 1; negative indices are 0. For any periodic orbit of the finite prefix through j−1 of exact period P, fix one phase. For column j, multiply the P one-bit maps with its two named precursor column words. The resulting map on the first bit is one of four types:
- a constant: exactly one cycle over this prefix, still of period P;
- a flip: exactly one cycle, of period 2P (its two possible initial bits differ by a shift of P);
- the identity: exactly two cycles of period P, one per initial bit.

This exhausts periodic lifts, since the return maps are on a two-state set. For a constant-only interval at fixed P, cache the **ordered pair** of precursor words, with their time phases. The next word is determined by that pair. Once a pair repeats, all subsequent results are forced, including the same constant maps; there is no untested assumption about a period seen over a long time. Clearing the cache whenever the branch or temporal period changes is allowed; it only delays detection.

## Certificate

Branches are listed as (zero-based new column, chosen first bit), with time phase reset by choosing zero at each flip extension. Tail starts are the certificate's detected starts, not claimed minimal handle lengths.

| Branch choices | Tail start | Time period | Space period | Tail type |
| --- | ---: | ---: | ---: | --- |
| (38,0),(40,0),(41,0) | 135 | 32 | 16 | A |
| (38,0),(40,0),(41,1),(48,0) | 261 | 32 | 16 | A |
| (38,0),(40,0),(41,1),(48,1) | 217 | 32 | 16 | A |
| (38,0),(40,1) | 70 | 32 | 160 | B |
| (38,1),(40,0) | 123 | 32 | 160 | C |
| (38,1),(40,1) | 383 | 64 | 32 | D |

Through width 38 there is only one cycle. It first splits at width 39, and the final six are all distinguished by width 49. Every terminal pair repeats through column 417, so the exhaustive procedure terminates. A prefix from any branch beyond its detected tail start yields that branch from a finite seed by zero completion. An arbitrary completion instead still joins one more column in at most P steps once its left pair agrees: the period return is constant. This proves the uniform positive invasion velocity required for robustness, without asserting the sharp speed.

Here is a full replay (JavaScript). The canonical tail comparison tries all joint time and space translations of its finite rectangle.

```js
const out=[];
function explore(j,u,v,seen,cols,branch){
 for(;j<=500;j++){
  const p=u.length,key=u.join("")+":"+v.join("");
  if(seen.has(key)){
   const h=seen.get(key)-2,s=j-seen.get(key);
   const W=Array.from({length:p},(_,t)=>
    cols.slice(h,h+s).map(w=>w[t%w.length]).join(""));
   if(!W.every(w=>w.length===s))throw Error("short tail");
   const tp=Array.from({length:p},(_,i)=>i+1).find(k=>p%k===0&&W.every((w,t)=>w===W[t%k]));
   const sp=Array.from({length:s},(_,i)=>i+1).find(k=>s%k===0&&W.every(w=>[...w].every((a,i)=>a===w[i%k])));
   let canon=null;
   for(let t=0;t<tp;t++)for(let x=0;x<sp;x++){
    let z="";
    for(let row=0;row<tp;row++){const a=W[(t+row)%tp].slice(0,sp);z+=a.slice(x)+a.slice(0,x);}
    if(canon===null||z<canon)canon=z;
   }
   const live=W.reduce((z,w)=>z+[...w].filter(a=>a==="1").length,0);
   if(32*live!==19*p*s)throw Error("tail average");
   out.push({h,p,s,tp,sp,canon,branch});return;
  }
  seen.set(key,j);
  const f=(c,t)=>(110>>((u[t%p]<<2)|(v[t%p]<<1)|c))&1;
  let a=0,b=1;for(let t=0;t<p;t++){a=f(a,t);b=f(b,t);}
  const word=(z,n)=>{const a=[];for(let t=0;t<n;t++){a.push(z);z=f(z,t);}return a;};
  if(a===0&&b===1){
   for(let z=0;z<2;z++){const w=word(z,p);explore(j+1,v,w,new Map,[...cols,w],[...branch,[j,z]]);}
   return;
  }
  if(a===b){const w=word(a,p);u=v;v=w;cols.push(w);}
  else{const w=word(0,2*p);u=[...v,...v];v=w;cols.push(w);seen.clear();}
 }
 throw Error("unclosed branch");
}
explore(1,[0],[1],new Map,[[1]],[]);
const classes=[...new Set(out.map(x=>x.canon))];
const summary=out.map(x=>[x.h,x.tp,x.sp,classes.indexOf(x.canon)]);
const expected=[[135,32,16,0],[261,32,16,0],[217,32,16,0],
 [70,32,160,1],[123,32,160,2],[383,64,32,3]];
if(JSON.stringify(summary)!==JSON.stringify(expected))throw Error(JSON.stringify(summary));
console.log(summary);
```

The six branches have exactly the same time-and-space average occupancy 19/32, so that scalar cannot distinguish them. The source's earlier explicitly constructed links agree with these four link types; the added step here is exhaustion of the rooted extension tree. Compare the simple [Rule 118 single four-cycle](fermat-rule118-all-width-four-cycle-and-left-wedge.md), where the same forward extension only needs a 12-column repeat.
