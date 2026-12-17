# The exact sparse edge budget for Paley(7) windings

The [full 21-edge model](https://github.com/eliottcassidy2000/math/blob/6ecf9b6b407bd9b613b8f2f424da95ee14d385ee/research/paley-seven-shared-edge-faults-dual-systole-exact.md) corrects up to two wrong shared edges. If only the winding pair is needed (not all individual edge values), a smaller fixed bank suffices.

Let D=2T+S+1, where T is the number of arbitrary wrong reports and S the number of visible erasures *on the retained bank*. For nontrivial abelian coefficients the exact minimum number of physical edge reads is:

| Required distance D | Minimum reads | Optimal banks |
|---:|---:|---:|
| 1 | 5 | 42 |
| 2 | 8 | 126 |
| 3 | 12 | 140 |
| 4 | 15 | 63 |
| 5 | 19 | 21 |
| 6 | 21 | 1 |

Thus one wrong edge needs exactly **12 reads**, and two wrong edges need **19** rather than 21. For D=3 one can omit the nine edges 01,02,03,04,12,23,24,34,36, with labels read as unordered endpoint pairs and the true cochain required to be closed. Mutation or erasure here is an edge-report error; the fourteen computed face sums are not trusted separately.

## Reduction to the dual-cycle support

A closed primal cochain is a conserved flow in the Heawood dual. Over any abelian group one can decompose such a flow into simple cycle flows inside its support: pick a spanning forest of the support, subtract the fundamental cycle for each chord with its chord value as coefficient, and use leaf elimination to show the residual flow on the forest is zero. Thus a nonzero winding must have a simple nonzero-winding cycle within its support. Conversely each of the essential cycles below has primitive integral winding, so assigning any nonzero coefficient to it creates a nonzero winding over the chosen group.

For a set of read edges B, the minimum distance between different winding outputs is therefore exactly min_C |B ∩ C| over essential simple dual cycles. This is sufficient for worst-case decoding and necessary by splitting the differing reported positions between two possible windings after erasures. A useful distinction: the complementary omissions can hide entire *contractible* cycles, which is why recovering every edge may require more than recovering the two periods.

## Complete replay

The seven-point directed triangle lists give the two face colors. Compute each dual cycle's period pair by crossing the shared primal edges, with the convention that a traversal from the positive face contributes +1 on the associated Paley arc. The census of essential cycles by length 6,8,10,12,14 is 21,21,63,42,24, and their integer period pairs are all primitive. The final monotone search enumerates the omission sets, pruning exactly when some essential cycle is no longer sufficiently observed.

```js
const mod=x=>(x%7+7)%7,F=new Set([1,2,4]),T=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const u=F.has(b-a),v=F.has(c-b),w=F.has(mod(a-c));
 if(u===v&&v===w)T.push(u?[a,b,c]:[a,c,b]);
}
const R=new Map(),key=(a,b)=>Math.min(a,b)+","+Math.max(a,b);
T.forEach((v,i)=>v.forEach((a,k)=>{
 const b=v[(k+1)%3],s=key(a,b);
 if(!R.has(s))R.set(s,[]);R.get(s).push(i);
}));
const K=[...R.keys()].sort(),E=new Map(K.map((e,i)=>[e,1<<i])),A=T.map(()=>[]);
for(const [s,[i,j]] of R){A[i].push([j,s]);A[j].push([i,s]);}
const col=T.map(()=>0),Q=[0];col[0]=1;
for(const i of Q)for(const [j] of A[i])if(!col[j]){col[j]=-col[i];Q.push(j);}else if(col[j]===col[i])throw Error();
const C=new Map(),pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let i=0;i<T.length;i++){
 function dfs(w,ar,mask){
  const j=w.at(-1);
  for(const [u,e] of A[j])if(u===i&&w.length>2){
   const z=mask|E.get(e);if(C.has(z))continue;
   const f=new Map(ar.concat([[e,col[j]]]));
   const sum=v=>v.reduce((z,a,k)=>{
    const b=v[(k+1)%v.length];return z+(f.get(key(a,b))??0)*(F.has(mod(b-a))?1:-1);
   },0);
   const x=sum([0,6,5]),y=sum([0,6,3]);
   if(x||y){if(gcd(Math.abs(x),Math.abs(y))!==1)throw Error("nonprimitive");C.set(z,[x,y]);}
  }else if(u>i&&!w.includes(u))dfs([...w,u],[...ar,[e,col[j]]],mask|E.get(e));
 }
 dfs([i],[],0);
}
const LC=[...C.keys()].sort((a,b)=>pop(a)-pop(b)), out=[];
for(let D=1;D<=6;D++){
 let best=0,n=0;
 function run(i,m,k){
  if(k+21-i<best)return;
  if(k>best){best=k;n=0;}
  if(i===21){if(k===best)n++;return;}
  const h=m|(1<<i);
  if(!LC.some(c=>pop(c&~h)<D))run(i+1,h,k+1);
  run(i+1,m,k);
 }
 run(0,0,0);out.push([21-best,n]);
}
if(JSON.stringify([6,8,10,12,14].map(n=>LC.filter(m=>pop(m)===n).length))!=="[21,21,63,42,24]"||
 JSON.stringify(out)!=="[[5,42],[8,126],[12,140],[15,63],[19,21],[21,1]]")throw Error("winding banks");
```
