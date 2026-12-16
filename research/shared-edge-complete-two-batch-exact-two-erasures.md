# The exact two-batch gap on complete shared-edge boards at two erasures

In the [complete shared-edge game](https://github.com/eliottcassidy2000/math/blob/a25314aeb2a85fab69b82d1a9c0cddeddb92d83f/research/shared-edge-erasures-complete-graph-triangular-budget.md), a query is one physical edge, capable of ruling out both endpoint rivals if it returns live zero. There are no wrong bits, only located erasures. With one erasure, two batches attain the known full-feedback optimum. With two erasures the exact two-batch cost is:
- 5 on K4 and 6 on K6, equal to full feedback;
- ceil(n/2)+3 for odd n≥5, one more than full feedback;
- n/2+4 for even n≥8, one more than full feedback.

## Constructions

Open with a maximum matching, leaving one isolate at odd order. With one erasure, an even board needs at most two follow-up edges to cover the two endpoints of the erased edge, or none when there was no erasure. An odd board needs two edges if there is an erased pair and an isolate, or two edges at the isolate when there is no erasure (to protect against one missing final reply).

With two allowed erasures and no erasure in the matching, there is at most one isolate, protected by three fresh edges. If one matched edge is erased, protect its two endpoints against one remaining erasure using four fresh reads. At odd order, use the two edges from the isolate to those endpoints and one additional edge at each endpoint; the isolate is thus protected too. If two matching edges were erased, cross-match their four endpoints, plus one edge for the odd isolate if necessary. No further erasure remains. This proves the main upper bounds.

For K4 open with a length-two path, leaving an isolate. The final batch needs three edges when no opening edge is erased, or when exactly one is erased and both uncovered vertices need degree two; the two uncovered vertices can share a fresh edge. If both opening edges are erased, use a fresh perfect matching. For K6 open with two disjoint length-two paths. One erasure leaves only one uncovered leaf, requiring two further edges. Two erasures either leave two leaves of different paths, or uncover all three vertices of one path. The former are joined by a fresh edge; the latter can be covered with two fresh edges. This attains the full-feedback lower bounds at these orders.

## Lower bound on arbitrary openings

Put q=ceil(n/2); suppose the budget is q+2 at odd order, or q+3 at even order n≥8. Write k for the opening size and z for the number of vertices isolated by the opening graph. When nothing was erased, each isolate needs three fresh incident reads. At most one shared credit is available per edge between two such isolates, so the tail needs at least max(ceil(3z/2),3z−binom(z,2)) reads. Also k≥ceil((n−z)/2). This rules out z≥2.

If z=1, the no-erasure branch already requires k+3, so the opening is forced to be a matching with one isolate at odd order, or one path of length two plus matching edges and an isolate at even order. Erase a sole-edge matching component. Its endpoints and the isolate now need two fresh incident reads each. Only two fresh edges among these three exist, because the edge between the matched endpoints was erased. The tail costs at least four, exceeding the budget in each case.

If z=0 and k=q at even order, the opening is a perfect matching and a single erased matching edge requires four final reads. If k=q+1 at even order or k=q at odd order, an isolated edge component is unavoidable: a graph with no isolates or edge components has components of size at least three and at least 2n/3 edges. Erasing that component again forces four more reads. For all larger k the budget leaves at most one tail read. If the opening has a leaf, erasing its sole read forces two further reads at that leaf. In the orders at issue, the remaining leaf-free possibility costs more than the budget, or has no tail and degree at most two (which cannot survive two erasures). This closes the lower bound.

These are literal shared edges in the observation model, not pooled XORs or multiplication-table cells.

```js
function exact(n,e,cap){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push(1<<i|1<<j);
 const A=(1<<n)-1, all=(1<<E.length)-1, memo=new Map;
 function tail(Q,U,b,d){
  if(!U)return true;
  if(!b)return false;
  const W=Array.from({length:n},(_,i)=>U>>i&1?d:0), key=[Q,U,b,d].join();
  if(memo.has(key))return memo.get(key);
  function go(A,b){
   const s=W.reduce((a,x)=>a+x,0);if(!s)return true;if(2*b<s||!b)return false;
   const i=W.findIndex(Boolean);
   for(let j=0;j<E.length;j++)if((A>>j&1)&&(E[j]>>i&1)){
    const x=[];for(let k=0;k<n;k++)if((E[j]>>k&1)&&W[k]){W[k]--;x.push(k);}
    const z=go(A^(1<<j),b-1);for(const k of x)W[k]++;if(z)return true;
   }
   return false;
  }
  const v=go(Q,b);memo.set(key,v);return v;
 }
 const size=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
 for(let H=0;H<=all;H++){
  const used=size(H);if(used>cap)continue;
  let ok=true;const J=E.map((_,i)=>i).filter(i=>H>>i&1);
  function branch(s,j,k){
   let U=A;for(const i of J)if(!(s>>i&1))U&=~E[i];
   if(!tail(all^H,U,cap-used,e-k+1))return false;
   if(k<e)for(let z=j;z<J.length;z++)if(!branch(s|(1<<J[z]),z+1,k+1))return false;
   return true;
  }
  if(branch(0,0,0))return true;
 }
 return false;
}
for(const [n,e,b] of [[3,1,3],[4,1,4],[5,1,4],[6,1,5],[4,2,5],[5,2,6],[6,2,6]]){
 if(exact(n,e,b-1)||!exact(n,e,b))throw Error([n,e,b]);
}

```
