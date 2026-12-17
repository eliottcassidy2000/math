# The Paley torus has shared-edge winding distance six

On the [Paley(7) triangular torus](https://github.com/eliottcassidy2000/abstract-structures/commit/484478eaddb43fd1a0fdf49ab794381df6adf7a1), the true edge reports take values in a nontrivial abelian group A, are skew under traversal reversal, and have zero sum around all fourteen faces. Now observe its 21 physical edge reports, with t arbitrary wrong edges and s marked erasures. The **two integral periods are recoverable exactly when 2t+s≤5**. In particular two wrong physical edges can be corrected, but three cannot. This is a different noise model from [corrupted transitive-triangle reports](https://github.com/eliottcassidy2000/math/commit/972c87a1e200a20ebe9e41183d267def6c87ff39): one wrong physical edge can corrupt multiple derived sums.

## Dual flow syndrome and minimum relative distance

Orient every face consistently with the torus. A shared edge contributes opposite signs to the two incident face sums. On the dual graph of the 14 faces, these sums are exactly the divergence of the physical edge report, with one chosen sign per dual edge. Thus a closed difference of two valid reports is a divergence-free flow on the dual graph. A nonzero support cannot have a degree-one vertex, since its coefficient then equals the nonzero divergence there. A finite graph with min degree at least two contains a simple cycle.

The dual graph has girth six. The replay constructs it directly by joining the directed triangular faces on their shared unordered edge; it finds no shorter cycle. Therefore every nonzero closed difference has at least six edges. Any two candidates for a noisy and partly erased observation differ in at most 2t+s edges, so at most one candidate is possible below six (even as a full edge array). The same face divergence gives the syndrome of the unknown errors; in the no-erasure case of at most two errors this pins their entire edge support and values, before integrating the periods.

To prove the bound for *period* recovery and not just recovery of a particular gauge, one needs a nongauge six-edge difference. In the forward convention of the ordered pairs below, take the cochain
```
edge:   01  05  04  46  34  13
value:   z   z   z  −z   z  −z
```
and zero elsewhere, with z a nonzero element of A. This is a flow around one dual hexagon and is closed. The two primal triangles (0,1,2,0) and (0,2,4,0) read periods (z,−z), so it is not a potential difference. When 2t+s≥6, choose up to s erased differences and split the other differing coordinates between the two hypotheses, making zero and this cochain share one possible observation. The period cannot then be uniquely recovered.

## What all 28 shortest candidates conceal

On a six-edge support every nonzero closed cochain is a single dual hexagon flow with a constant coefficient up to orientation. The finite enumeration gives 28 unoriented hexagons. Seven are pure gauge (their two periods vanish; for the seven primal vertex stars this is the difference of one vertex potential). Each of the other three period directions, up to simultaneous sign, occurs seven times:
```
(1,−1), (1,0), (0,1).
```
The coefficients are integral and each listed nongauge direction remains nongauge for any nonzero z in any abelian group. The 7/21 split is precisely why a count of minimal undetectable edge syndromes alone does not identify the lost winding.

## Replay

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
const T=[V(0,1,2),V(0,2,4)],H={};let low=Infinity;
function walk(root,path,edges,u){
 for(const [v,e] of adj[u]){
  if(v===root&&path.length>=3){
   low=Math.min(low,path.length);
   if(path.length===6&&path[1]<u){
    const F=Array(21).fill(0);
    [...edges,e].forEach((h,i)=>F[h]=s[path[i]]*f[path[i]][h]);
    const sums=T.map(t=>t.reduce((a,z,i)=>a+z*F[i],0));
    const key=sums.find(z=>z)!==undefined&&sums.find(z=>z)<0?sums.map(z=>-z).join():sums.join();
    H[key]=(H[key]??0)+1;
   }
   continue;
  }
  if(v>root&&!path.includes(v)&&path.length<6)walk(root,[...path,v],[...edges,e],v);
 }
}
for(let u=0;u<14;u++)walk(u,[u],[],u);
if(low!==6||Object.keys(H).length!==4||["0,0","1,-1","1,0","0,1"].some(k=>H[k]!==7))
 throw Error("dual census");
```

Only the edge observations are noisy here; a mixed experiment with separately erroneous face and edge reports needs a different decoder. The distinction mirrors the [quartic legality versus timing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-clocks-shared-witness-bank.md) warning: a changed physical input can invalidate several derived observations at once.
