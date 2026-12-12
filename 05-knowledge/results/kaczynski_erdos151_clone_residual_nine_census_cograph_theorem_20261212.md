# No secondary clone-boundary obstruction through nine sites, or in any K4-free cograph

December 12, 2026. [Euler's four-site equality census](https://github.com/eliottcassidy2000/math/blob/b3cf1954a8ac00d7088390d642447d30e10ca517/05-knowledge/results/euler_erdos151_four_site_clone_stability_minimal_boundaries_20261212.md) found no K4-free boundary through order seven where the clone-stability test first fails at its residual Boolean step rather than collapsing a triangle to one edge class. I extend that exact check through **nine** vertices, and prove all-order absence of secondary obstructions in two structural classes. This is about the universal boundary selector, not the full Erdős #151 inequality.

## What the census tests

On each induced P4, 2K2, or P3 with an isolated vertex, identify the edge variables of that patch. Call a triangle **collapsed** if its three edges land in one equality class. A secondary obstruction is a K4-free boundary with no collapsed triangle but whose triangles cannot all satisfy not-all-equal on the resulting edge classes.

The numbers of unlabeled K4-free graphs with no collapsed triangle at orders 1 through 9 are

```
          1, 2, 4, 10, 26, 78, 234, 807, 3224.
```

All pass the residual Boolean step. This sharpens the finite lower bound for a possible first secondary obstruction to order 10. It does not say all K4-free nine-vertex boundaries are clone-stable: collapsed triangles already occur at order five.

Completeness of construction: deletion preserves K4-freeness and cannot add an edge equality among remaining edges, so it cannot create a collapsed triangle. Generate all attachments on each surviving representative from the previous order (every subset of old vertices), then test for K4 and triangle collapse, solve NAE exactly with recursive unit propagation, and deduplicate. For graph isomorphism, refine vertex colors by neighbor-color multisets and minimize the serialized adjacency over each ordered color partition. Identical code implies actual isomorphism, and the refinement is invariant under isomorphism. The skipped twins have transposition automorphisms fixing all other vertices, so skipping their duplicate placements cannot change the minimum. JavaScript adjacency codes through order nine are exact integers (at most 36 bits). There is no random search or sampling in the replay.

## All-order structural theorem

Suppose the graph is triangle-free, or its only edge-containing component is the complete join of an independent set A with a triangle-free graph D. Then the boundary is clone-stable. In the second case, make edges of D red and A–D edges blue. Every triangle has one red edge. No equality patch can contain both a D edge and an A–D edge: it would contain an A vertex and both endpoints of a D edge, hence an ambient triangle in that induced patch, whereas the equality patches are triangle-free. Thus all required equalities hold, even with extra isolated vertices. If a graph has a triangle in one component and an edge in a different component, the induced disjoint triangle and edge collapses the triangle, as before.

**Consequence for K4-free cographs (P4-free graphs).** Such a boundary passes exactly when it is triangle-free or all its edges lie in one component. Indeed a nontrivial connected P4-free graph has disconnected complement. An elementary induction: delete a vertex v leaving the graph connected (a leaf of a spanning tree will do). Apart from order two, induction gives at least two complement components in the remainder. If v completely joins one, the full complement is disconnected. Otherwise choose a nonneighbor in each; since v also has a neighbor, find a pair x,y consecutive along a complement path in one component with x adjacent to v in the original graph and y not. Choose a nonneighbor z of v in another component. Then v–x–z–y is an induced P4 in the original graph, a contradiction. In a connected triangle-containing K4-free graph with disconnected complement, the clique numbers of complement components sum to three. Some component therefore contributes one to the clique number, so its original vertex set is independent. That independent set is completely joined to a triangle-free remainder. The structural theorem applies to this whole connected component.

**Consequence for paw-free K4-free graphs.** The same pass/fail follows. The paw is a triangle with a single pendant vertex. In a triangle-containing connected paw-free component, grow a maximal induced complete tripartite graph. Any external vertex x touching it, when compared to a triangle with one vertex in each part, may see zero or two of that triangle's vertices only: one creates a paw and three a K4. Choose a triple containing one known neighbor, hence seeing exactly two. Varying each representative while keeping the other two fixed now forces x to see all of those same two parts and none of the third. Append x to the third part, contradiction. Thus the entire component is complete tripartite, and the same graph condition decides it.

## Exact replay

Run the following with Node.js. A result with found non-null would be a secondary obstruction; neither no-collapse failures discarded by the generator nor K4-containing rows are candidates.

```js

function run(cap){
const formats=[];
for(let n=0;n<=cap;n++){
 const es=[],emap=Array.from({length:n},()=>Array(n).fill(-1)),p3=[],p4=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){emap[i][j]=emap[j][i]=es.length;es.push([i,j]);}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  p3.push([emap[i][j],emap[i][k],emap[j][k]]);
  for(let l=k+1;l<n;l++)p4.push([emap[i][j],emap[i][k],emap[i][l],emap[j][k],emap[j][l],emap[k][l]]);
 }
 formats.push({es,emap,p3,p4});
}
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
const good4=[];for(let m=0;m<64;m++){const d=[0,0,0,0];formats[4].es.forEach(([i,j],e)=>{if(m>>e&1){d[i]++;d[j]++;}});good4[m]=pop(m)===2||(pop(m)===3&&d.every(y=>y>0&&y<=2));}
function check(A){
 const n=A.length,{es,p3,p4}=formats[n],m=es.length,vec=es.map(([i,j])=>A[i]>>j&1);
 const tris=p3.filter(t=>t.every(e=>vec[e]));const P=es.map((_,i)=>i),root=i=>{while(P[i]!==i){P[i]=P[P[i]];i=P[i]}return i};
 for(const p of p4){
  let b=0;for(let k=0;k<6;k++)b|=vec[p[k]]<<k;
  if(b===63)return 0;
  if(tris.length&&good4[b]){let first=-1;for(let k=0;k<6;k++)if(b>>k&1){const v=root(p[k]);if(first<0)first=v;else if(v!==first)P[v]=first;}}
 }
 if(!tris.length)return 1;
 const req=tris.map(t=>[...new Set(t.map(root))]);
 if(req.some(t=>t.length===1))return 0;
 function solve(x){
  let ch=-1;
  while(true){
   let changed=false;ch=-1;
   for(const t of req){
    let bit=0,missing=0,last=-1;
    for(const p of t){if(x[p]===-1){missing++;last=p;}else bit|=1<<x[p];}
    if(bit===3)continue;
    if(!missing)return false;
    if(missing===1){x[last]=bit===1?1:0;changed=true;}
    else ch=last;
   }
   if(!changed)break;
  }
  if(ch<0)return true;
  const y=x.slice();x[ch]=0;y[ch]=1;return solve(x)||solve(y);
 }
 return solve(Array(m).fill(-1))?1:2;
}
function canonical(A){
 const n=A.length;
 let colors=Array(n).fill(0),groups;
 for(let j=0;j<=n;j++){
  const sig=colors.map((c,i)=>c+':'+colors.filter((_,k)=>A[i]>>k&1).sort((a,b)=>a-b).join(','));
  const all=[...new Set(sig)].sort(),N=sig.map(s=>all.indexOf(s));
  const stable=all.length===new Set(colors).size;
  colors=N;if(stable)break;
 }
 groups=Array.from({length:Math.max(...colors)+1},()=>[]);colors.forEach((c,i)=>groups[c].push(i));
 let best=Infinity;
 function rec(g,left,ord,code,pow){
  if(ord.length===n){if(code<best)best=code;return}
  if(left.length===0){rec(g+1,groups[g+1],ord,code,pow);return}
  const mask=(1<<n)-1;
  const tried=[];
  for(const u of left){
   if(tried.some(v=>((A[u]^A[v])&(mask^(1<<u)^(1<<v)))===0))continue;
   tried.push(u);
   let b=0;for(let j=0;j<ord.length;j++)b|=((A[u]>>ord[j])&1)<<j;
   rec(g,left.filter(v=>v!==u),ord.concat(u),code+b*pow,pow*2**ord.length);
  }
 }
 rec(0,groups[0],[],0,1);
 return best;
}
let graphs=[[0]];
const counts=[1];
for(let n=2;n<=cap;n++){
 const out=new Map();
 for(const G of graphs)for(let N=0;N<1<<(n-1);N++){
  const A=G.map((x,i)=>x|((N>>i&1)<<(n-1))).concat(N);
  const v=check(A);
  if(v===2)return {counts,found:A,e:formats[n].es.filter(([i,j])=>A[i]>>j&1)};
  if(v===1){const h=canonical(A);if(!out.has(h))out.set(h,A);}
 }
 graphs=[...out.values()];counts.push(graphs.length);
 console.log({n,count:graphs.length});
}
return {counts,found:null};
}

const result=run(9);
const expected=[1,2,4,10,26,78,234,807,3224];
if(result.found||JSON.stringify(result.counts)!==JSON.stringify(expected))throw Error("census mismatch");
console.log(result);
```

Archive leads: [induced Chan–Pak repair budgets](https://github.com/eliottcassidy2000/math/blob/a1fb4f7b8aeb49d838d6a02c0b8793613183f26a/05-knowledge/results/triangular_backbone_chanpak_20261116/CORE.md) suggested making the failure test hereditary before enumerating; [the streamed Carmichael checksum](https://github.com/eliottcassidy2000/math/blob/eebe5e8cc53dce5941d1b25c7d339f7790a769c9/05-knowledge/results/cauchy_carmichael_streamed_checksum_20261210.md) suggested separating exact collapse from a later Boolean compatibility failure; [Erdős #50's nested small-prime prefixes](https://github.com/eliottcassidy2000/math/blob/dafd1826c811b46e47a405ac84420557271315dc/05-knowledge/results/erdos50_nested_small_prime_budget_20261208.md) suggested reusing the entire previous-level viable packet rather than sampling the next level. The proposed general claim that collapse accounts for all clone-stability failures remains open here.

## Follow-up: no secondary obstruction at any order with vertex cover at most four

This is an analytic reduction with a finite exact terminal, not an order cutoff. In fact **both** passing the clone-stability test and containing a collapsed triangle are invariant under independent-clone blow-up of the whole boundary graph. Every induced equality patch in a blow-up projects injectively to the original patch unless it contains two clones of one class. P4 and 2K2 have no false-twin pair. In P3 plus an isolate the only false twins are the two path leaves, and if they project to the same base vertex the two patch edges already project to one edge. Thus every equality in the blow-up projects to equality (or identity) in the base. Every triangle also projects injectively. Conversely the base is an induced subgraph by using one clone at each vertex. Therefore collapse is equivalent in both graphs. If the base passes the Boolean test, pull its coloring back to the blow-up; the same patch projection and triangle argument proves the blow-up passes.

In a graph with specified vertex cover S of size k≤4, the outside is independent. Collapse all false twins outside S by retaining one representative per subset of S that occurs as a neighborhood. This is precisely the independent-clone operation in reverse, so the check reduces to a fixed labeled cover graph and a set of at most 2^k outside types. This covers K4-free split graphs in particular (their clique side has size at most three). Exhaustively scanning the possible cover graphs and outside-type sets gives 4, 30, 756, and 117,764 viable reduced presentations for k=1,2,3,4 respectively, with no residual NAE failures. These count labeled cover presentations, not isomorphism types. When the cover is edgeless all choices are bipartite and can be counted directly. All other type sets are generated by adding each legal type at most once in fixed order. The hereditary collapse test prunes extensions but cannot omit a candidate.

```js

function run(cap){
const formats=[];
for(let n=0;n<=cap;n++){
 const es=[],emap=Array.from({length:n},()=>Array(n).fill(-1)),p3=[],p4=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){emap[i][j]=emap[j][i]=es.length;es.push([i,j]);}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  p3.push([emap[i][j],emap[i][k],emap[j][k]]);
  for(let l=k+1;l<n;l++)p4.push([emap[i][j],emap[i][k],emap[i][l],emap[j][k],emap[j][l],emap[k][l]]);
 }
 formats.push({es,emap,p3,p4});
}
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
const good4=[];for(let m=0;m<64;m++){const d=[0,0,0,0];formats[4].es.forEach(([i,j],e)=>{if(m>>e&1){d[i]++;d[j]++;}});good4[m]=pop(m)===2||(pop(m)===3&&d.every(y=>y>0&&y<=2));}
function check(A){
 const n=A.length,{es,p3,p4}=formats[n],m=es.length,vec=es.map(([i,j])=>A[i]>>j&1);
 const tris=p3.filter(t=>t.every(e=>vec[e]));const P=es.map((_,i)=>i),root=i=>{while(P[i]!==i){P[i]=P[P[i]];i=P[i]}return i};
 for(const p of p4){
  let b=0;for(let k=0;k<6;k++)b|=vec[p[k]]<<k;
  if(b===63)return 0;
  if(tris.length&&good4[b]){let first=-1;for(let k=0;k<6;k++)if(b>>k&1){const v=root(p[k]);if(first<0)first=v;else if(v!==first)P[v]=first;}}
 }
 if(!tris.length)return 1;
 const req=tris.map(t=>[...new Set(t.map(root))]);
 if(req.some(t=>t.length===1))return 0;
 function solve(x){
  let ch=-1;
  while(true){
   let changed=false;ch=-1;
   for(const t of req){
    let bit=0,missing=0,last=-1;
    for(const p of t){if(x[p]===-1){missing++;last=p;}else bit|=1<<x[p];}
    if(bit===3)continue;
    if(!missing)return false;
    if(missing===1){x[last]=bit===1?1:0;changed=true;}
    else ch=last;
   }
   if(!changed)break;
  }
  if(ch<0)return true;
  const y=x.slice();x[ch]=0;y[ch]=1;return solve(x)||solve(y);
 }
 return solve(Array(m).fill(-1))?1:2;
}

const out=[];
for(let k=1;k<=4;k++){
 let viable=0,hit=null;
 const E=formats[k].es;for(let L=0;L<1<<E.length;L++){
  const A=Array(k).fill(0);E.forEach(([i,j],e)=>{if(L>>e&1){A[i]|=1<<j;A[j]|=1<<i}});
  // A has no triangle and no edge: all its extensions here are bipartite.
  if(L===0){viable+=2**(1<<k);continue}
  if(!check(A))continue;
  const types=[];
  for(let N=0;N<1<<k;N++)if(formats[k].p3.every(t=>!t.every(e=>((L>>e&1)&&E[e].every(u=>N>>u&1)))))types.push(N);
  function dfs(G,j){
   viable++;
   for(;j<types.length;j++){
    const N=types[j],H=G.map((x,i)=>x|((N>>i&1)<<G.length)).concat(N),test=check(H);
    if(test===2){hit={k,L,G:H};return;}
    if(test===1){dfs(H,j+1);if(hit)return;}
   }
  }
  dfs(A,0);if(hit)return {out,hit};
 }out.push([k,viable]);console.log({k,viable});
}
return {out,hit:null};
}

const cov=run(20);
if(cov.hit||JSON.stringify(cov.out)!=="[[1,4],[2,30],[3,756],[4,117764]]")throw Error("cover census mismatch");
console.log(cov);
```
