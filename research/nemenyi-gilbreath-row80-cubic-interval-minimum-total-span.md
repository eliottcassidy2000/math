# The shortest total-span one-wrong-report bank on the 24 named row-80 cuts

Keep the 24 verified marks and 24 bad witnesses from the [fixed-noise theorem](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md), but price a report by its physical rank span. Among **three-edge-connected banks of 36 fixed distinct intervals** on those 24 endpoints, the exact minimum total span is **738,233**. This complements the [length-optimal initial cycle for one wrong report with feedback](https://github.com/eliottcassidy2000/math/blob/0c2dc16bafd642ba912a45cfe0bad9bb6f8fc64a/research/gauss-gilbreath-row80-one-wrong-sharp-25-distinct-intervals.md). The optimal total span here is for a fixed cubic measurement graph; it is not a statement about all possible endpoint sets. A second construction below simultaneously minimizes the longest interval within this class.

## Parity sets every gap's price

List the marked ranks in increasing order x1,…,x24. Each bad witness shifts exactly its corresponding selected mark, and no other selected mark, so any one-error certificate needs degree at least 3 at every mark. At 36 reports the graph is therefore cubic. Cubicity makes the boundary of the first k vertices have parity k mod 2. In a three-edge-connected bank every odd rank cut therefore has ≥3 crossing edges and every even one has ≥4. This is a restriction on the graph class: the single-mark witnesses do not imply that every successful arithmetic observer is three-edge-connected. Each interval contributes its length exactly once per consecutive rank gap it crosses, giving the bound

    Σ_{k=1}^{23} (3 + 1[k even]) (x_(k+1) − x_k) = 738233.

## Attaining graph

Use the Hamilton cycle that goes up the odd-index rail, crosses from vertex 23 to 24, comes back down the even-index rail, then closes from 2 to 1. Add the matching with edge (1,24) and edges (2,3),(4,5),…,(22,23). The graph is simple and cubic.

The Hamilton cycle crosses each rank gap exactly twice. The matching crosses each odd gap once and each even gap twice, attaining the weighted bound at every gap. To prove it is three-edge connected, a cut with more than two cycle edges is already safe. Otherwise each side is an arc of the cycle. If 1 and 24 are separated, their matching edge crosses. If they are on the same side, the other arc cannot cross either rail junction (one junction uses 1 and the other uses 24); it lies entirely on one parity rail. Every matching edge joins opposite rails, so that arc has a crossing matching edge. This proves the required connectivity and hence the full finite one-wrong-report certificate.

The rank formula generalizes to any even number ≥4 of ordered marks for degree-three connectivity, with the same construction. It does not turn the finite arithmetic certificate into an infinite Gilbreath theorem.

## Simultaneous bottleneck optimum on the same marks

The smallest rank must have three distinct neighbors. Its third nearest possible neighbor is rank 104,065, at distance 72,511. No cubic bank on these marks can improve that bottleneck. The following 36-edge graph in **zero-based sorted mark indices** attains both **72,511 maximum span** and **738,233 total span**:

```js
const E=[[0,1],[0,2],[1,2],[0,3],[3,4],[2,4],[3,5],[1,6],[5,6],[6,7],[5,8],[7,8],[4,9],[9,10],[7,10],[9,11],[11,12],[8,12],[11,13],[10,14],[13,14],[14,15],[15,16],[12,16],[15,17],[13,18],[17,18],[18,19],[19,20],[16,20],[17,21],[19,22],[21,22],[20,23],[21,23],[22,23]];
```

This is a different graph from the two-rail construction. To find it, use the prefix crossing equalities to prescribe the number of neighbors to the left of each vertex: 0 at the first mark, 3 at the last, 1 at other even one-based indices and 2 at other odd indices. Sweep the marks in order, close the prescribed number of open edges from distinct earlier vertices and never allow span above 72,511. Filter candidate cubic graphs by connectivity after any two edge deletions.

A short independent verifier checks the explicit certificate using x equal to the named cuts in increasing order:
```js
function verify(x,E){
 let n=x.length,d=Array(n).fill(0),total=0,max=0;
 for(const [i,j] of E){d[i]++;d[j]++;let z=x[j]-x[i];total+=z;max=Math.max(max,z);}
 if(d.some(a=>a!==3)||E.length!==36||new Set(E.map(e=>e.join())).size!==36
     ||total!==738233||max!==72511)throw Error("length or degree");
 for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
  let S=new Set([0]),m;
  do {m=S.size;
    for(let k=0;k<E.length;k++)if(k!==a&&k!==b){
      const [i,j]=E[k];if(S.has(i)||S.has(j)){S.add(i);S.add(j);}
    }
  }while(S.size!==m);
  if(S.size!==n)throw Error("two-edge deletion disconnects");
 }
}
```
Thus the length-minimal fixed one-lie graph need not trade total against maximum span on this particular marked set. This concerns span, not the earlier question of minimizing the number of adaptive attempts.

## Exact census of simultaneous optimizers

There are **15,066,624** different unordered banks in this graph class that attain both minima on the 24 fixed marks. The sweep counts cut graphs directly, not oriented traversals or orders of queries. At each step it stores the multiset of source indices of open edges; the same source may have several stubs, but the current vertex must close each distinct source at most once (simplicity). For every coloring of the distinct open sources, store the minimum number of already crossing edges over historical colorings with that boundary, separately according to which colors have appeared. Clip all counts at three. This keeps precisely the information required for the final 3-edge-connectivity test. At any point if both colors have appeared but all open sources are on one side with a cut cost below three, the remaining vertices can extend that side and witness a permanent failure.

The following replay uses x as the sorted list of 24 marked ranks. For the smaller cases x=[0,1,2,3] and x=[0,1,2,3,4,5] with no length restriction, it gives one and six graphs respectively, also obtained by enumerating all simple graphs.
```js
function count(x,U){
 const n=x.length,mem=new Map();
 function go(j,S,F){
  if(j===n)return F[3]>=3?1n:0n;
  const key=j+":"+S.join()+":"+F.join("");
  if(mem.has(key))return mem.get(key);
  const L=j===0?0:j===n-1?3:j%2?1:2, A=[...new Set(S)], q=A.length;
  let ans=0n;
  for(let B=0;B<1<<q;B++){
   let b=B,k=0;while(b){b&=b-1;k++;}if(k!==L)continue;
   const V=A.filter((_,i)=>B>>i&1);if(V.some(i=>x[j]-x[i]>U))continue;
   const T=S.slice();for(const i of V)T.splice(T.indexOf(i),1);
   for(let q=L;q<3;q++)T.push(j);
   if(j+1<n&&T.some(i=>x[j+1]-x[i]>U))continue;
   const C=[...new Set(T)], G=new Uint8Array(4<<C.length).fill(3);
   for(let a=0;a<1<<q;a++)for(let c=0;c<2;c++){
    let b=0, add=0;
    for(let p=0;p<q;p++)if(B>>p&1)add+=(a>>p&1)^c;
    if(add>=3)continue;
    C.forEach((i,p)=>{b|=(i===j?c:(a>>A.indexOf(i)&1))<<p;});
    for(let f=0;f<4;f++){
     let g=(b<<2)|(f|(1<<c));G[g]=Math.min(G[g],F[(a<<2)|f]+add);
    }
   }
   if(C.length&&(G[3]<3||G[((1<<C.length)-1)*4+3]<3))continue;
   ans+=go(j+1,T,G);
  }
  mem.set(key,ans);return ans;
 }
 return go(0,[],Uint8Array.of(0,3,3,3));
}
if(count(x,72511)!==15066624n)throw Error("cubic census");
```
