# Cactus links turn weighted two-sheet page repair into a single parity join

The [corner code for partial cyclic repair](https://github.com/eliottcassidy2000/math/commit/1846ccb57c41e576b92f171422fbcf928a8a7fec) and the [surface parity join](https://github.com/eliottcassidy2000/math/commit/7eafedabdd3e1df12b6d3cd3831cb48fe1df39fd) suggest a wider class: graphs with arbitrary junctions whose vertex links are cacti (each link edge belongs to at most one simple cycle). This includes every graph of undirected book cap two, even with boundary edges or disconnected links, and some graphs of cap four or higher. Allow nonnegative weights on the triangles. The result concerns triangle-preserving **two-sheet covers with deck-reversing orientations**, not unconstrained orientations on all cover degrees.

## Exact weighted optimization

Make one node for every simple link cycle, tagged with its original vertex, plus a dummy node *. Assign each corner (face f at vertex v) to the node of the unique cycle in L(v) containing the corresponding link edge, or to * if that link edge is on no cycle. At each face put three candidate edges between its three corner nodes, each of cost w(f). Keep parallel edges and allow loops in this auxiliary graph; the edges retain their face names.

Let T consist of the odd-length link-cycle nodes, and also the dummy exactly when needed to make |T| even. Then the minimum total weight of transitive triangles **per sheet** is exactly the minimum cost of a T-join in the auxiliary graph.

**Lower bound.** Every transitive face has two unmixed corners (both incident arrows in, or both out). Mark their auxiliary edge. Cyclic faces mark nothing. As one goes around any simple link cycle, the number of mixed corners is even, so the number of unmixed ones has the cycle's length parity. Thus the marked edges have odd-degree set T; the dummy parity is forced by all other nodes. Deck reversal preserves which corners are mixed, so the projected face and its marked edge are unambiguous. Total cost is just the sum of the weights of the transitive faces.

**Upper bound.** Take a minimum-cost join of minimum cardinality. It uses at most one candidate from each face: replace two sides of its auxiliary triangle by the third, or delete all three if the third was also selected. This preserves the entire parity boundary, does not increase cost, and strictly decreases cardinality. The argument still holds when some corner nodes coincide. Declare the chosen endpoints of each selected face unmixed, and all other corners mixed. For a link cactus, the simple cycles span its cycle space (one may delete one edge from each cycle to get a forest). Thus the local cut requirements are consistent in each link component: every cycle has an even number of mixed requirements. Integrate these requirements along paths to incident-edge bits σ(v,u). As before δ(uv)=1+σ(v,u)+σ(u,v) is the voltage of a two-sheet graph cover, and its sum on a triangle is zero since the triangle has one or three mixed corners. The lifted orientation obtained by toggling σ on sheet one reverses under the deck flip. It realizes precisely the selected faces as transitive. This also makes the algorithm a standard weighted parity-join (shortest paths and minimum-weight pairing), rather than search over all corner bits.

When books have cap two, every link component is a cycle or path. Splitting vertices into link components produces the same auxiliary parity problem as taking that split graph, leaving path-component endpoints unconstrained, and charging each edge the cheaper of its incident faces. This recovers the surface rule when every link is one cycle. It is distinct from the [signed face-dual reduction for same-order weighted orientation](https://github.com/eliottcassidy2000/math/commit/92fb89fa7f3233c13bc9c69046f01f4c8c3f6e56); the cover can remove nontrivial global phase obstructions but not the odd link cycles.

## Two literal fixtures

Glue two five-wheel graphs at their hubs. The combined hub has even degree, but its link has two odd components. The minimum is two transitive faces, not zero; it is attained even without a cover. For weights (4,6,7,2,5) and (9,8,7,3,4) on the two rims' faces, the optimum is 5. Gluing the wheels along a spoke instead gives a graph with a four-page book and a hub link of two 5-cycles meeting at a vertex. It is still in the cactus class and still needs exactly two transitive faces. The other endpoint's link is a star (no cycle constraint). Both numbers are verified by all literal orientations below.

Neither this polynomial-time restricted orientation problem nor the cactus hypothesis is inferred for arbitrary extremizers of Erdős #600.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
function fixture(weights){
 const F=[];
 for(let j=0;j<2;j++)for(let i=0;i<5;i++)F.push([0,1+5*j+i,1+5*j+(i+1)%5]);
 const E=[],idx=new Map(),TF=[],link=Array.from({length:11},()=>new Map());
 const linkAdd=(v,a,b)=>{const L=link[v];if(!L.has(a))L.set(a,[]);L.get(a).push(b);};
 F.forEach(([a,b,c],f)=>{
  const V=[a,b,c];TF.push([]);
  for(let j=0;j<3;j++){
   const x=V[j],y=V[(j+1)%3],z=V[(j+2)%3];
   linkAdd(x,y,z);linkAdd(x,z,y);
   const u=Math.min(x,y),v=Math.max(x,y),k=u+','+v;
   if(!idx.has(k)){idx.set(k,E.length);E.push({u,v,w:Infinity,faces:0});}
   const i=idx.get(k),e=E[i];e.w=Math.min(e.w,weights[f]);e.faces++;
   TF[f].push([i,+ (x>y)]);
  }
 });
 const M=Array.from({length:11},()=>new Map()), types=[];
 for(let v=0;v<link.length;v++)for(const a of link[v].keys())if(!M[v].has(a)){
  const ids=new Set([a]);
  for(const b of ids)for(const q of link[v].get(b))ids.add(q);
  const ty=[...ids].every(b=>link[v].get(b).length===2)?(ids.size%2?'odd':'even'):'free';
  const k=types.length;types.push(ty);
  for(const b of ids)M[v].set(b,k);
 }
 assert(types.filter(t=>t==='odd').length===2,'hub must split into two odd links');
 const masks=E.map(({u,v})=>(1<<M[u].get(v))^(1<<M[v].get(u)));
 let fixed=0,target=0;
 types.forEach((t,j)=>{if(t!=='free')fixed|=1<<j;if(t==='odd')target|=1<<j;});
 let orient=Infinity,join=Infinity;
 const N=1<<E.length, p=new Int32Array(N), w=new Int32Array(N);
 for(let x=0;x<N;x++){
  if(x){const q=x&(x-1),j=31-Math.clz32(x^q);p[x]=p[q]^masks[j];w[x]=w[q]+E[j].w;}
  if((p[x]&fixed)===target)join=Math.min(join,w[x]);
  let bad=0;
  for(let f=0;f<TF.length;f++){
   const [[i,a],[j,b],[k,c]]=TF[f],u=((x>>i)&1)^a,v=((x>>j)&1)^b,z=((x>>k)&1)^c;
   if(u!==v||v!==z)bad+=weights[f];
  }
  orient=Math.min(orient,bad);
 }
 return [orient,join];
}
const a=fixture(Array(10).fill(1)),b=fixture([4,6,7,2,5,9,8,7,3,4]);
assert(a.join()==='2,2'&&b.join()==='5,5','weighted witness');
console.log({a,b});
const key=(a,b)=>a<b?a+','+b:b+','+a;
const G=[];
for(let w=0;w<2;w++){
 const rim=w===0?[1,2,3,4,5]:[1,6,7,8,9];
 for(let i=0;i<5;i++)G.push([0,rim[i],rim[(i+1)%5]]);
}
const edges=new Map(),L=Array.from({length:10},()=>new Map());
const add=(j,u,v,f)=>{const z=L[j].get(u)??[];z.push([v,f]);L[j].set(u,z);};
const F=G.map(([x,y,z],f)=>{
 const a=[x,y,z], b=[];
 for(let i=0;i<3;i++){const u=a[i],v=a[(i+1)%3],w=a[(i+2)%3],k=key(u,v);
  if(!edges.has(k))edges.set(k,edges.size);b.push([edges.get(k),+(u>v)]);
  add(u,v,w,f);add(u,w,v,f);
 }return b;
});
const cycles=new Map();
for(let v=0;v<10;v++)for(const s of L[v].keys()){
 function dfs(x,visited,path){for(const [y,f] of L[v].get(x)){
  if(y===s){if(path.length>=2){const z=[...path,f].sort((a,b)=>a-b).join();cycles.set(v+':'+z,z);}continue;}
  if(y<s||visited.has(y))continue;visited.add(y);dfs(y,visited,[...path,f]);visited.delete(y);
 }}
 dfs(s,new Set([s]),[]);
}
assert([...cycles.keys()].sort().join(';')==='0:0,1,2,3,4;0:5,6,7,8,9','two cactus cycles');
let best=10;
for(let x=0;x<1<<edges.size;x++){
 let bad=0;for(const [[i,a],[j,b],[k,c]] of F){const u=((x>>i)&1)^a,v=((x>>j)&1)^b,z=((x>>k)&1)^c;if(u!==v||v!==z)bad++;}
 if(bad<best)best=bad;
}
assert(edges.size===19&&best===2,'book-four cactus repair');console.log({book4best:best});
```
