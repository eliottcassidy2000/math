# The exact error distance of the cyclic-triangle dictionary for DRTs

**Proved, December 12, 2026.** Let T be a doubly regular tournament of order n=4d−1≥7. Record its full labeled cyclic-triangle bit vector. The closest bit vector from any tournament other than T and its reversal is at Hamming distance exactly **2d−1=(n−1)/2**. If rivals are required to be regular of the same order, their distance is at least **4d−2=n−1**. This complements the [marked six-cycle reconstruction](https://github.com/eliottcassidy2000/math/commit/9c4489501a3e29de261c0834ccc2d47e74303025) and [Hadamard's quadratic read](https://github.com/eliottcassidy2000/math/commit/5bb14c1702f7d446dbaf8d424ecd6763747dfec7); the budgets here are for the underlying labeled triangle record, not directly for sparse six-cycle queries.

There is a sharper statement about positive-only observations: erase at most 2d−2 of T's cyclic triangles. Form the hypergraph with the unordered tournament arcs as vertices and the surviving cyclic triangles as 3-hyperedges. Either it is connected, or its sole nontrivial defect is an isolated arc whose d incident cyclic triangles were all erased. Thus fewer than d missing positive triangles never cost uniqueness, and the minimal failures have an explicit classification.

## Local linkage

At vertex v, the spokes separate into 2d−1 incoming and 2d−1 outgoing. Link two opposite spokes when they occur together in a cyclic triangle at v. This is a d-regular bipartite graph: each arc lies in d cyclic triangles, by subtracting the common-outneighbor count d−1 from the outdegree 2d−1. Two vertices on the same side of the link graph have at most d−1 common link neighbors, since common outneighbors and common inneighbors in the full tournament both number d−1.

Suppose a link cut has smaller shore size s, with p and q vertices on its two bipartite sides. Its edge boundary has size ds−2e where e≤pq is the internal edge count. If 2≤s≤2d−2 then

    ds−2e ≥ ds−s²/2 ≥ 2d−2.

For d≥3, equality in this range requires s=2 or s=2d−2, equality p=q, and a complete bipartite smaller shore. If s=2d−1 and {p,q}≠{d,d−1}, the smaller color class in the shore has size at most d−2, so e≤d(d−2) and the boundary has size at least 3d. In the remaining case, among the d−1 vertices facing d possible inside neighbors, at most one can be adjacent to all d, by the common-neighbor bound. Thus e≤d(d−1)−(d−2), and the boundary has size at least 3d−4>2d−2 for d≥3. For d=2 each link is a six-cycle: a proper nonsingleton shore with a two-edge boundary has its two boundary edges disjoint.

## Global survival after erasure

If all links remain connected, the triangle hypergraph is connected: each vertex's spokes belong to one component, and any two stars share their common arc. Even if just one link, at v, fails, the other stars still connect all arcs, since every arc has an endpoint different from v.

Suppose a link is disconnected after the erasures and there is a cut in it with both shores nonsingleton. The preceding bound forces exactly 2d−2 erasures, all in that link, and they are the cut edges. No spoke in this link loses every incident edge. For d≥3, the complete bipartite smaller shore has at least one retained neighbor per vertex, and a spoke outside it sees at most d−1 possible neighbors across the cut. For d=2 the two deleted edges are disjoint. Every other link receives only erasures of triangles containing its common arc with v, and hence receives at most d−1 of them. Each of those other links is still connected (the minimum cut is d: the singleton bound is d and all nonsingleton cuts cost at least 2d−2). Thus there is no global failure in this case.

Otherwise each disconnected link can isolate just one spoke, with the remaining spokes connected. Any isolated spoke forces all d cyclic triangles on its arc to have been erased. Two different arcs can share at most one cyclic triangle, so isolating both costs at least 2d−1. Therefore, if there is any global disconnection, there is exactly one globally isolated arc; removing it leaves connected links on the remaining spokes and hence one global component. Conversely erasing all d incident triangles always isolates that arc.

## Bit distance

A cyclic triple of T is also cyclic in a rival tournament only if its three orientations are unchanged or all reversed. With at most 2d−2 lost positive bits, the hypergraph statement implies that the rival either equals T up to reversal, or differs from it by a single arc up to reversal. Flipping one arc destroys d cyclic triangles and creates d−1, since the latter are the directed two-step paths across that arc, giving exactly 2d−1 bit changes. This proves the claimed minimum against any rival. In particular at most d−1 adversarial triangle-bit errors, or mixed errors e and erasures s with 2e+s≤2d−2, preserve uniqueness.

If both the source and the rival are regular, their numbers of cyclic triangles agree: the number of transitive triples is the sum of binomial(outdegree(v),2). So lost and gained positives are equal in number. A single-arc flip cannot preserve regularity. The erasure result forces at least 2d−1 lost positives, and the full distance is at least twice that. This is a lower bound, not claimed sharp for the regular subcode.

## Replay

All 368,937 erasure patterns through the indicated cap on Paley 7 and Paley 11 were checked by literal hyperedge connectivity; every failure was solely the isolated arc stated above. Also checked 17,195 one- or two-arc flips on five Paley orders. The all-order proof does not assume vertex-transitivity or a Paley construction.

```js
function paley(n){
 const S=new Set(Array.from({length:n-1},(_,i)=>(i+1)**2%n));
 const edges=[],A=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=A[j][i]=edges.length;edges.push(S.has(j-i));}
 const triples=[],since=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const t=[A[i][j],A[j][k],A[i][k]], b=+edges[t[0]]===+edges[t[1]]&&edges[t[0]]!==edges[t[2]];
  triples.push(t);since.push(b);
 }
 return {edges,triples,since};
}
function replay(){
 let erasures=0, failures=0, flips=0;
 for(const n of [7,11,19,23,31]){
  const {edges,triples,since}=paley(n), M=edges.length,d=(n+1)/4;
  const T=triples.filter((_,i)=>since[i]), stars=Array.from({length:M},()=>[]);
  T.forEach((t,i)=>t.forEach(x=>stars[x].push(i)));
  if(stars.some(v=>v.length!==d))throw Error("not DRT");
  if(n<=11){
   const R=new Uint8Array(T.length), lost=new Uint8Array(M),P=new Int16Array(M);
   function find(x){while(P[x]!==x)x=P[x];return x;}
   function test(){
    for(let x=0;x<M;x++)P[x]=x;
    T.forEach(([x,y,z],i)=>{if(!R[i]){P[find(y)]=find(x);P[find(z)]=find(x);}});
    let active=-1;for(let x=0;x<M;x++){
     const root=find(x);
     if(lost[x]===d){if(root!==x)throw Error("missing isolate");failures++;}
     else if(active<0)active=root;else if(active!==root)throw Error("second component");
    }
    erasures++;
   }
   function go(start,k){test();if(k===2*d-2)return;for(let i=start;i<T.length;i++){R[i]=1;T[i].forEach(x=>lost[x]++);go(i+1,k+1);R[i]=0;T[i].forEach(x=>lost[x]--);}}
   go(0,0);
  }
  function testFlip(xs){
   let D=0;const U=new Set(xs);
   triples.forEach((t,i)=>{const [a,b,c]=t.map(j=>edges[j]!==U.has(j));D+=Number((a===b&&a!==c)!==since[i]);});
   if(D<2*d-1 || (xs.length===1&&D!==2*d-1))throw Error([n,xs,D]);flips++;
  }
  for(let x=0;x<M;x++){testFlip([x]);if(n<=19)for(let y=x+1;y<M;y++)testFlip([x,y]);}
 }
 return {erasures,failures,flips};
}
console.log(replay());
```
