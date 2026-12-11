# Three prime flags: polynomial at block size three, NP-complete at four

This sharpens [the earlier size-six hardness bound](https://github.com/eliottcassidy2000/math/commit/c50734f27c6ac3274efabcb5f703be6f3732a498). A flag is a nested sequence of partitions of the same labeled roots. A carrier is an undirected graph connecting each block internally. All three flags end at the whole vertex set, so connectedness is required; that final block is excluded from the size bound.

**Theorem.** With exactly three flags and all proper blocks of size at most three, minimum-cost carrier is polynomial-time solvable, even for nonnegative edge costs and forbidden edges. With proper blocks of size at most four it is NP-complete already for the complete host, unweighted carrier edges, and the three valuation flags at 2,3,5 of heights 0,1,2. Thus four is the first hard constant block size in this model (unless P=NP).

## Weighted algorithm for blocks of size at most three

Deduplicate identical proper blocks. First test that every block's induced allowed host is connected. A two-element block forces its pair. A three-element block with two allowed edges forces both; with three allowed edges it allows at most one omission. Let E_in be the union of allowed internal edges of all proper blocks. Every successful solution connects each entire component of E_in internally (paths inside the given blocks suffice). Thus the minimum outside cost is exactly a minimum spanning tree on the contracted components, using the external host edges. If that graph is disconnected there is no solution. All remaining optimization is to maximize the cost saved by omissions from E_in, never omitting a forced edge and using each triple constraint at most once.

Use the distinct triples as constraint vertices. Each optional pair gives a weighted set of incident triples, of size one, two, or three. A singleton is the edge to a private dummy; a double is a matching edge between its vertices. The only obstacle to ordinary matching would be an optional pair in three distinct triples. Such a pair uses all three flags, once each. In any of its three triples, its other two sides are private to that triangle constraint: in either other flag the two endpoints of the shared pair already lie in a different triple, excluding a shared side to this third vertex. Nested pairs inside the triple may force a private side but cannot create a nonprivate side. Therefore every size-three omission choice is an isolated gadget with only three singleton alternatives, and two such gadgets never touch. For its optimum choose the larger of the shared edge's saving and the sum of the best private savings in each of its three triples (zero if no private edge is eligible). Remove the gadget. The remaining problem is exactly [weighted matching](https://doi.org/10.6028/jres.069b.013). Subtract all savings from the full internal cost and add the contracted spanning-tree cost.

## Hardness at size four: a colored cubic cover

Use the NP-hard independent-set problem for a cubic simple connected graph G supplied with a proper three-edge-coloring, e.g. [Bulteau–Fertin–Rusu, Lemma 3](https://pagesperso.ls2n.fr/~fertin-g/PAPERS/JDA-ISAAC09.pdf#page=7), which even gives planar 2-connected instances. Equivalently, seek its minimum vertex cover τ(G). Duplicate each vertex to v+ and v−. For each color, the lower line of its flag has the separate pairs {u+,v+}, {u−,v−} for each edge uv of that color. The next line merges each of those pairs to the quartet {u+,v+,u−,v−}. The final line connects the whole board. The coloring guarantees each line is a partition.

The two shore copies of every original edge are forced, at cost 2|E(G)|. Each quartet then needs a cross-shore edge. Any cross-shore edge between copies of distinct vertices can help only the quartet of that original pair (if adjacent); replace it by a vertical edge at either endpoint, which can help this quartet and possibly others. Thus the cross-edge cost is exactly τ(G), since selecting the vertical edges at a vertex cover meets every quartet. The shore graphs are already connected and any chosen vertical edge joins them. So the optimum is
```
                  2|E(G)| + τ(G).
```
Set each edge's prime exponent to 0 inside a lower block, 1 inside an upper block but not a lower one, and 2 otherwise. These weights realize the three flags on a complete host, at primes 2,3,5. A carrier is a polynomial certificate, completing NP-completeness.

## Exact low-order replay

The replay compares the weighted reduction with complete allowed-host enumeration on 224 weighted boards, including explicitly three-shared constraints, nested forced pairs, and forbidden edges. For the very small replay only, the weighted-matching objective is evaluated by subset DP; the general algorithm uses polynomial weighted matching.

```js
function tests(){
 const INF=1e9;let r=437;const rng=n=>((r=(Math.imul(r,1664525)+1013904223)>>>0)>>>9)%n;
 const key=(u,v)=>u<v?u+","+v:v+","+u;
 function parts(n,B,E){
  let p=Array.from({length:n},(_,i)=>i),f=x=>p[x]===x?x:f(p[x]);
  for(let [u,v]of E)if(B.includes(u)&&B.includes(v))p[f(u)]=f(v);
  return B.map(f);
 }
 function connected(n,B,E){return new Set(parts(n,B,E)).size<=1;}
 function reduction(n,E,C){
  let forced=new Set(),inside=new Set(),tri=C.filter(x=>x.length===3);
  for(let B of C){let es=E.filter(([u,v])=>B.includes(u)&&B.includes(v));
   if(!connected(n,B,es))return INF;
   for(let [u,v]of es){inside.add(key(u,v));if(es.length===B.length-1)forced.add(key(u,v));}}
  let save1=0,used=new Set(),slots=Array(tri.length).fill(0);
  const eligible=E.filter(([u,v])=>inside.has(key(u,v))&&!forced.has(key(u,v))).map(([u,v,w])=>({w,idx:tri.flatMap((B,i)=>B.includes(u)&&B.includes(v)?[i]:[])}));
  for(let {w,idx}of eligible)if(idx.length===1)slots[idx[0]]=Math.max(slots[idx[0]],w);
  for(let {w,idx}of eligible)if(idx.length===3){if(idx.some(i=>used.has(i)))throw Error("overlap");
   save1+=Math.max(w,idx.reduce((s,i)=>s+slots[i],0));for(let i of idx)used.add(i);}
  const F=eligible.filter(o=>!o.idx.some(i=>used.has(i)));
  const memo=new Map();
  function f(i,mask){if(i===F.length)return 0;let k=i+":"+mask;if(memo.has(k))return memo.get(k);
   let m=F[i].idx.reduce((s,j)=>s|(1<<j),0),v=f(i+1,mask);
   if(!(m&mask))v=Math.max(v,F[i].w+f(i+1,mask|m));memo.set(k,v);return v;}
  let init=E.filter(([u,v])=>inside.has(key(u,v))),V=Array.from({length:n},(_,i)=>i),p=parts(n,V,init),z=0;
  const g=x=>p[x]===x?x:g(p[x]);
  for(let [u,v,w]of [...E].sort((a,b)=>a[2]-b[2]))if(g(u)!==g(v)){p[g(u)]=g(v);z+=w;}
  if(new Set(V.map(g)).size>1)return INF;
  return init.reduce((s,e)=>s+e[2],0)+z-save1-f(0,0);
 }
 function brute(n,E,C){let ans=INF,V=Array.from({length:n},(_,i)=>i);for(let z=0;z<2**E.length;z++){
  let v=0,A=[];for(let i=0;i<E.length;i++)if(z>>i&1){v+=E[i][2];if(v>=ans)break;A.push(E[i]);}
  if(v<ans&&connected(n,V,A)&&C.every(B=>connected(n,B,A)))ans=v;
 }return ans;}
 let count=0;
 for(let n=4;n<=6;n++)for(let k=0;k<64;k++){
  const E=[],m=new Map();for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rng(5))E.push([i,j,1+rng(12)]);
  for(let j=0;j<3;j++){
   let V=Array.from({length:n},(_,i)=>i);
   while(V.length){let C=[];const s=Math.min(1+rng(3),V.length);
    while(C.length<s)C.push(V.splice(rng(V.length),1)[0]);
    C.sort((a,b)=>a-b);if(C.length>=2){m.set(C.join(),C);if(C.length===3&&rng(2))m.set(C.slice(0,2).join(),C.slice(0,2));}
   }
  }
  const C=[...m.values()];if(reduction(n,E,C)!==brute(n,E,C))throw Error("board");count++;
 }
 // All three sharing one side, with optional private links and weights.
 for(let k=0;k<32;k++){
   const C=[[0,1,2],[0,1,3],[0,1,4]];
   if(k&1)C.push([0,2]);if(k&2)C.push([1,3]);if(k&4)C.push([0,4]);
   const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(rng(4))E.push([i,j,1+rng(20)]);
   if(reduction(5,E,C)!==brute(5,E,C))throw Error("shared");count++;
 }
 return count;
}
if(tests()!==224)throw Error("census");
```
