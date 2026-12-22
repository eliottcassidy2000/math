# Erdős 151: fully pinched bipartite cubic components are impossible
2026-12-22. **Theorem.** In the existing minimum degree-nine counterexample reduction, no fully pinched bipartite cubic triangular-module component H can occur. This combines the radius-zero square cover, a four-square ladder obstruction, finite square-cluster closure, and the original three-page collar. The nonbipartite square-containing and partially pinched regimes remain.

Inputs: [radius-zero square cover](https://github.com/eliottcassidy2000/math/commit/ab68a9cfb936f03b488d66343743ae2b62347ac6), [private square obstruction](https://github.com/eliottcassidy2000/math/commit/aff77e9242f65441d1ba3043e7610ef703c4ec7b), and [double-square capacity compiler](https://github.com/eliottcassidy2000/math/commit/71d49567350d17d3d1a8952a51aaf4c722ebf5da). The collar is four high-face neighbors, four low arms of exactly three pages, and one extra four-page center adjacent to all four low arms and no high-face neighbor.

## 1. A four-square ladder subgraph is forbidden, irrespective of how it continues
A ladder of four squares has five rungs and eight rail edges (13 internal seams). Its six interior vertices have all three edges in the patch. Test capacity only at internal edge-sites whose BOTH endpoints are interior. Their four close-neighbor connectors are all named internal seams, so every ordinary closing label and its duplicates are already known. Any internally determined return forces an actual physical adjacency; count symmetrically at both endpoint sites. At a tested site the number of novel distinct neighbors is bounded by one extra center plus its duplicate-arm count. No ordinary closing label at that site can come from an unknown outside seam.

At the four boundary vertices the residual edges may be shared: since the graph is simple and bipartite, the only possible direct additions between boundary vertices join opposite rails across the two end rungs. Enumerate neither, either, or both (four choices). Distinct exterior stubs can end at the same outside vertex but remain distinct edge-sites, and cannot have high-face contact with a tested site because both endpoints of that site already have degree three inside the patch. Every one of 4·8192=32768 matching charts fails the tested-site capacity. Thus any H containing this ladder subgraph is impossible, not just a ladder component with open ends.

## 2. Exhaust the remaining square-connected shapes by a finite closure
Every vertex of bipartite H belongs to a square. Square-connected components mean connected components in the intersection graph of all squares. In a cubic graph, squares sharing a vertex necessarily share an edge. Starting with one square, form every possible square-connected union by appending a length-three path between endpoints of an existing edge, with two distinct intervening vertices chosen among current vertices or at most two new ones; require simple bipartite degree≤3, and reject any graph containing the forbidden four-square ladder. Deduplicate by exact graph isomorphism. There are exactly NINE isomorphism types in the entire closure, with (vertices, edges, squares):
  (4,4,1), (6,7,2), (7,9,3), (8,11,4), (8,12,6),
  (6,8,5), (6,9,9), (8,10,3), (5,6,3).
The replay is a finite closed transition search, not a guessed cutoff. All nine unions have the property that any two degree-two boundary vertices of opposite bipartite colors are already adjacent or have distance three. Therefore if a whole square-connected component is one of these types, there cannot be an unmarked internal boundary chord: that chord would either duplicate an edge or produce another square in the component. The exterior spokes can be modeled as distinct stub labels for the internal-return test as in the double-square proof. Shared external endpoints could only give a high-face return if that return's four-edge walk forms a square containing a spoke, impossible. An unknown connector could only give a triangle, pentagon or square containing itself, likewise impossible for an ordinary closing pair not already in the patch ledger.

## 3. The local receiver eliminates every type
For the one-square component use the previous analytic proof (the capacity-only test is too weak there). For every other noncubic patch, all sewing bits fail the exact novel-neighbor budget, 0 survivors. The two closed types are cube (8,12,6) and K3,3 (6,9,9). They deserve the actual three-page constraint rather than another observation budget:
- Cube: 10 capacity survivors; 4 survive K4-freeness of the forced internal physical graph; none survive the condition that each known low closing edge has at most three common neighbors. Each of the four has a known low with four.
- K3,3: 512 capacity survivors; 2 survive K4-freeness and low/high page caps. In both, the forced graph has degree six at all nine sites, consisting exactly of its four high-face and two known low neighbors. Every known low edge already has three forced common neighbors. But the extra center at any endpoint i must be adjacent to the known low arm x and to i. It cannot already be one of those three common neighbors: its edge to i is not among the six forced edges (all of them are high-face or known low, whereas the center is neither). Hence this known low edge ix would have a fourth page, contradiction. This works whether the extra center were inside or outside the nine sites.

Thus every possible square-connected component is forbidden. The proof retains actual named comparison endpoints, not a graph on collapsed multiplicities.

## Exact replay (JavaScript)
```js
const ladder=Array.from({length:5},(_,i)=>[2*i,2*i+1]).concat(Array.from({length:4},(_,i)=>[[2*i,2*i+2],[2*i+1,2*i+3]]).flat());
const LA=Array.from({length:10},()=>[]);ladder.forEach(([u,v])=>{LA[u].push(v);LA[v].push(u)});
function info(E){
 let n=1+Math.max(...E.flat()),A=Array.from({length:n},()=>new Set);
 for(let [u,v] of E){A[u].add(v);A[v].add(u)}
 if(A.some(a=>a.size>3||a.size<2))return null;
 let c=Array(n).fill(-1),Q=[0];c[0]=0;
 for(let u of Q)for(let v of A[u]){if(c[v]<0){c[v]=1-c[u];Q.push(v)}else if(c[v]===c[u])return null}
 let sq=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){let k=[...A[u]].filter(x=>A[v].has(x)).length;sq+=k*(k-1)/2}
 return {E,n,A,c,sq:sq/2,key:n+':'+E.length+':'+sq+':'+A.map(a=>a.size).sort().join(',')};
}
function iso(I,J){
 let n=I.n,P=Array(n).fill(-1),used=Array(n).fill(false);
 function rec(t){if(t===n)return true;let u=-1,C=null;
  for(let x=0;x<n;x++)if(P[x]<0){let cs=[];for(let y=0;y<n;y++)if(!used[y]&&I.A[x].size===J.A[y].size&&P.every((z,w)=>z<0||I.A[x].has(w)===J.A[y].has(z)))cs.push(y);if(!cs.length)return false;if(C===null||cs.length<C.length){u=x;C=cs}}
  for(let y of C){P[u]=y;used[y]=true;if(rec(t+1))return true;P[u]=-1;used[y]=false}return false;
 }return rec(0);
}
function hasL(I){
 if(I.n<10)return false;let P=Array(10).fill(-1),used=Array(I.n).fill(false);
 function rec(t){if(t===10)return true;let u=-1,C=null;
  for(let x=0;x<10;x++)if(P[x]<0){let cs=[];for(let y=0;y<I.n;y++)if(!used[y]&&LA[x].length<=I.A[y].size&&LA[x].every(w=>P[w]<0||I.A[y].has(P[w])))cs.push(y);if(!cs.length)return false;if(C===null||cs.length<C.length){u=x;C=cs}}
  for(let y of C){P[u]=y;used[y]=true;if(rec(t+1))return true;P[u]=-1;used[y]=false}return false;
 }return rec(0);
}
function chart(E,m,safe,closed){
 const n=1+Math.max(...E.flat()),A=Array.from({length:n},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 let capacity=0,free=0,pages=0,final=0;
 for(let mask=0;mask<2**m;mask++){
  let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set),G=E.map(()=>new Set),H=E.map(()=>new Set);
  const put=(i,j)=>{G[i].add(j);G[j].add(i)};
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(E[i].some(u=>E[j].includes(u))){put(i,j);H[i].add(j);H[j].add(i)}
  for(let e=0;e<m;e++){let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);M[e]={};O[e]={};
   for(let k=0;k<2;k++){let a=p[k],b=q[k^((mask>>e)&1)],c=q[k^1^((mask>>e)&1)];M[e][a]=b;M[e][b]=a;O[e][a]=c;O[e][c]=a;L[a].push(b);L[b].push(a);put(a,b)}
  }
  for(let i=0;i<E.length;i++)for(let v=0;v<m;v++){let f=O[v][i];if(f===undefined||f>=m)continue;let x=M[f][v];if(H[i].has(x)||L[i].includes(x)||i===x)continue;R[i].add(x);R[x].add(i);put(i,x)}
  if(R.some((r,i)=>safe[i]&&r.size>1+L[i].length-new Set(L[i]).size))continue;
  capacity++;if(!closed)continue;
  let K4=false;for(let i=0;i<m;i++)for(let j of G[i])if(j>i)for(let k of G[j])if(k>j&&G[i].has(k))for(let l of G[k])if(l>k&&G[i].has(l)&&G[j].has(l))K4=true;
  if(K4)continue;free++;
  const pg=(i,j)=>[...G[i]].filter(k=>G[j].has(k)).length;
  if(G.some((s,i)=>[...s].some(j=>pg(i,j)>(L[i].includes(j)?3:4))))continue;
  pages++;
  // If all forced neighbors are high-face or known low, a saturated known
  // low edge cannot accommodate the distinct extra center common neighbor.
  if(G.some((s,i)=>s.size===H[i].size+new Set(L[i]).size&&L[i].some(j=>pg(i,j)===3)))continue;
  final++;
 }return [capacity,free,pages,final];
}
for(let p=0;p<4;p++){
 let E=ladder.map(x=>x.slice()),ext=10;
 for(let j=0;j<2;j++){let u=j,v=8+(j^1);if((p>>j)&1)E.push([u,v]);else E.push([u,ext++],[v,ext++])}
 let safe=E.map(([u,v],i)=>i<13&&u>=2&&v>=2&&u<8&&v<8);
 if(chart(E,13,safe,false)[0])throw Error('ladder');
}
let seen=new Map,todo=[[[0,1],[1,2],[2,3],[0,3]]],out=[];
while(todo.length){
 let E=todo.pop(),I=info(E);if(hasL(I))continue;
 let B=seen.get(I.key)||[];if(B.some(J=>iso(I,J)))continue;B.push(I);seen.set(I.key,B);out.push(I);
 // Exact closure: append any square sharing an edge, with no new edge
 // constraints except cubic/bipartite and the forbidden ladder.
 let n=I.n;
 for(let [u,v] of E)for(let a=0;a<n+2;a++)for(let b=0;b<n+2;b++){
  if(new Set([u,v,a,b]).size!==4||a===n+1&&b<n||b===n+1&&a<n)continue;
  let F=[...E,...[[u,a],[a,b],[b,v]]].map(([p,q])=>[Math.min(p,q),Math.max(p,q)]);
  F=[...new Map(F.map(e=>[e.join(','),e])).values()];let J=info(F);if(J&&J.sq>I.sq)todo.push(F);
 }
}
if(out.length!==9)throw Error('closure shape count');
for(let I of out){
 const n=I.n,m=I.E.length,E=I.E.map(e=>e.slice()),ports=I.A.map((a,i)=>a.size===2?i:-1).filter(i=>i>=0);
 for(let u of ports){let d=Array(n).fill(-1),Q=[u];d[u]=0;for(let x of Q)for(let y of I.A[x])if(d[y]<0){d[y]=d[x]+1;Q.push(y)}
  if(ports.some(v=>d[v]%2===1&&d[v]>3))throw Error('possible unknown chord');
 }
 let ext=n;for(let u of ports)E.push([u,ext++]);
 let r=chart(E,m,E.map(()=>true),ports.length===0);
 console.log(n,m,I.sq,r);
 if(I.sq===1)continue; // analytically excluded
 if(ports.length?r[0]!==0:r[3]!==0)throw Error('surviving isolated cluster');
}
```

This is an all-order exclusion of the bipartite fully pinched case, not a proof that all triangular-module components are bipartite, and not the whole Erdős 151 conjecture. The remaining nonbipartite square-containing clusters may use pentagons to discharge the exact same return demands, suggesting a mixed square/pentagon seam bank.
