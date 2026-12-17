# Adaptive Paley(7) edge erasures: windings versus full repair

The [fixed winding frontier](https://github.com/eliottcassidy2000/math/blob/c81ec769dddc053e037fd2c93ba6df61c8c18524/research/first-42-paley-torus-sparse-edge-winding-sharp-bank.md) leaves a large question for visible erasures: do we need to buy redundancy at every edge in advance? No. The **exact adaptive worst-case budgets** for up to e erased reads, with every edge probed at most once, are:

| e | Winding, fixed | Winding, adaptive | Full edge cochain, adaptive |
|---:|---:|---:|---:|
| 0 | 5 | 5 | 8 |
| 1 | 8 | 6 | 9 |
| 2 | 12 | 8 | 10 |
| 3 | 15 | 9 | 11 |
| 4 | 19 | 11 | 12 |
| 5 | 21 | 12 | 13 |

Visible erasures are not arbitrary wrong edge values. Six erasures can hide an entire essential six-cycle and no strategy can guarantee winding recovery. Every valid clean edge report is assumed part of a true closed cochain; the facial sums are constraints on truth, not trusted extra observations.

## Exact adaptive reduction

Let B be successfully observed edges and F erased edges. The winding is determined precisely when B hits all 171 essential simple dual cycles, by the [primitive winding-support theorem](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md). For any consistent clean transcript the compatible cochains are a translate of the same kernel. The all-zero clean transcript is therefore sufficient for lower bounds; choosing the next edge based on returned values offers no additional guarantee beyond using erasure locations.

Suppose the initial budget is L+e. If the current successful set B cannot fit in any hitting set of size L disjoint from F, the adversary can spend all remaining erasures immediately. After those, only L−|B| successes can be afforded, so recovery is impossible. In our ranges an eligible smaller hitting set can always be padded to size L with nonerased edges. Precompute all hitting sets of size L and keep only those extending B outside F. Querying an unused edge not present in their union cannot succeed even on the unerased branch, so test only the other edges. A candidate wins iff both branches win (the erase branch only when a fault is left). Stop as soon as B hits every essential cycle. This is an exact finite game, with state determined by B and F.

The good-bank list sizes for L=5,6,7 are 42,1295,14784. Affine edge transitivity permits always starting with edge 01. The replay checks (L,e)=(5,1) succeeds, (5,2) fails, (6,2) and (6,3) succeed, (6,4) fails, and (7,4),(7,5) succeed. Monotonicity gives the unlisted failures; clean needs five by the [diamond characterization](https://github.com/eliottcassidy2000/math/blob/7afb46d8680d75195c0a7b9f644ff612bcdfa962/research/torus-clean-winding-bank-genus-and-paley-diamond-proof.md). All three comparisons use physical edges, not the independent triangle read model of the Fano–heptagon atlas.

For one erasure, an explicit small strategy is to query 01,02,04,12,14 in that order while no erasure occurs. If the erased read is the first, second, third, fourth or fifth, respectively, the remaining completion is:
```
02 03 04 24 34
03 06 16 36
05 12 25
14 24
24
```
Each completion keeps the previous successes, avoids the erasure, and makes a five-edge winding bank.

## Full repair has a direct adaptive proof

The unread subgraph in the Heawood dual must be a forest for the entire cochain to be determined. Its initial cycle rank is 21−14+1=8. Whenever an unread cycle remains, it contains an edge not already erased: the girth is six and at most five physical edges are erased. Query that edge. A successful read removes a nonbridge, lowering the unread cycle rank by one. An erasure leaves the edge unread and spends one fault. Thus at most 8+e queries suffice. Conversely any strategy can be made to suffer its e erasures first, and needs at least eight successes on the all-zero transcript. This proves exactness independent of any decision-tree search.

The [prior full-repair contraction theorem](https://github.com/eliottcassidy2000/math/blob/53c99467b3e90eee982ad3cf7d35aec310b8a393/research/ramanujan-paley-torus-full-edge-versus-winding-sharp-bank.md) is about fixed banks. The [zero-wedge threshold quotas](https://github.com/eliottcassidy2000/math/blob/8df9805b62ff6143f7b16bbdd4cf23e8b88b5da7/research/zero-wedge-proper-row-general-modulus-prime-power-surcharge.md) motivate looking for a private undetectable difference; here it is an essential dual cycle. The [quartic adaptive fault theorem](https://github.com/eliottcassidy2000/math/blob/a72c6fca034e4eb3179ae7aa9ebbbe43e66e3212/research/gilbreath-quartic-alias-fixed-adaptive-noisy-intercept-budgets.md) motivates charging faults only on the executed path, not at every potential read. Neither finite reconstruction theorem establishes a prime-wall bound.

```js
const Q=new Set([1,2,4]),N=x=>(x+7)%7,E=[];
for(let x=0;x<7;x++)for(let y=x+1;y<7;y++)E.push([x,y]);
const id=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const V=(a,b,c)=>{
 const q=Array(21).fill(0);
 for(const [x,y] of [[a,b],[b,c],[c,a]])q[id(x,y)]=x<y?1:-1;
 return q;
};
const f=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const s=[Q.has(N(b-a)),Q.has(N(c-b)),Q.has(N(a-c))];
 if(s.every(x=>x===s[0]))f.push(V(a,b,c));
}
const adj=Array.from({length:14},()=>[]);
for(let e=0;e<21;e++){
 const [u,v]=f.map((x,i)=>x[e]?i:-1).filter(i=>i>=0);
 adj[u].push([v,e]);adj[v].push([u,e]);
}
const s=Array(14).fill(0);s[0]=1;const todo=[0];
for(const u of todo)for(const [v,e]of adj[u]){
 const t=-s[u]*f[u][e]*f[v][e];
 if(!s[v]){s[v]=t;todo.push(v);}else if(t!==s[v])throw Error("orient");
}

const T=[V(0,1,2),V(0,2,4)], cycles=[];
function walk(root,path,edges,u){
 for(const [v,e] of adj[u]){
  if(v===root&&path.length>=3){
   if(path[1]<u){
    const h=[...edges,e],g=T.map(t=>h.reduce((sum,b,i)=>sum+t[b]*s[path[i]]*f[path[i]][b],0));
    if(g.some(x=>x))cycles.push({mask:h.reduce((m,e)=>m|(1<<e),0),len:h.length,g});
   }
  }else if(v>root&&!path.includes(v))walk(root,[...path,v],[...edges,e],v);
 }
}
for(let i=0;i<14;i++)walk(i,[i],[],i);
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const cmp=(a,b)=>a.len-b.len;
cycles.sort(cmp);

const C=cycles.map(x=>x.mask), ALL=(1<<21)-1, good=B=>C.every(c=>c&B);
function go(L,e){
 const A=[];for(let z=(1<<L)-1;z<=ALL;){if(good(z))A.push(z);const b=z&-z,h=z+b;z=h+(((h^z)>>>2)/b>>>0);}
 const mem=new Map();
 function rec(B,F,A,s){
   if(!A.length)return false;
   if(good(B))return true;
   const key=B+F*(1<<21);
   if(mem.has(key))return mem.get(key);
   let Q=A.reduce((acc,a)=>acc|a,0)&~(B|F);
   while(Q){const bit=Q&-Q;Q^=bit;
     if((!s||rec(B,F|bit,A.filter(x=>!(x&bit)),s-1))&&rec(B|bit,F,A.filter(x=>x&bit),s)){
       mem.set(key,true);return true;}}
   mem.set(key,false);return false;
 }
 const ok=(!e||rec(0,1,A.filter(x=>!(x&1)),e-1))&&rec(1,0,A.filter(x=>x&1),e);return {ok,states:mem.size,total:A.length};
}
const checks=[[5,1,true],[5,2,false],[6,2,true],[6,3,true],[6,4,false],[7,4,true],[7,5,true]];for(const [L,e,expect] of checks){const r=go(L,e);if(r.ok!==expect)throw Error('budget');console.log(L,e,r);}
```
