# Erdős #151: seven irreducible signed links, and a doubled crowded-edge bound

[Bikov, Theorem 8.2](https://arxiv.org/pdf/1604.03716#page=19) already gives the degree-eight cutoff and seven **unsigned** eight-vertex neighborhood graphs that can obstruct a monochromatic-triangle-free extension. Here is the finer signed table, plus a census-free consequence for links of triangle-codegree at most three. This concerns the K4-free edge-Ramsey certificate route, not the full conjecture.

## 1. Under triangle-codegree three, low-degree core vertices need four crowded contacts

Let G be K4-free and minimal under edges and vertices among graphs that cannot be red/blue edge-coloured avoiding monochromatic triangles. Every edge belongs to at least two triangles (otherwise reinsert it), so a link vertex a in L_v=G[N(v)] has degree at least two. Assume every edge of G belongs to at most three triangles, so L_v has only degrees two and three. Call the corresponding degree-three spokes crowded.

**If v has degree at most nine, it has at least four crowded spokes.** Consequently if n_lo vertices have degree at most nine, E_c >= n+n_lo; in particular E_c >= 2n when maximum degree is at most nine. This sharpens the [previous n bound under this codegree cap](https://github.com/eliottcassidy2000/math/blob/2395ffb304742b9d288424a105a299132176a59b/05-knowledge/results/shannon_erdos151_isolated_crowded_edges_link_path_matching_glue_20261212.md). A locally tight example with just two crowded spokes first needs ten neighbors.

Proof: The number of degree-three link vertices is even. Zero leaves disjoint cycles, always satisfiable. With two, they lie in the same component by parity. Suppress the degree-two interiors. The remaining 3-regular multigraph on two vertices is either a theta (three links between them) or a dumbbell (one link and two loops); other components are separate cycles. For any given coloring of G-v, a link edge in color c forbids just (c,c) on the corresponding two spokes. Along a subdivided path the endpoint relation omits at most one pair, so three theta paths leave at least one of the four pairs. In a dumbbell either even petal forbids no value of its trapped endpoint, leaving some assignment to the two endpoints regardless of the connector. Thus both petals must be odd to obstruct extension. They are disjoint and triangle-free, requiring at least 5+5 vertices. Equality on ten neighbors is just two pentagons joined by an edge and is locally realizable: alternate signs round each odd petal so that the same endpoint bit is forced on both sides, and have the connector forbid that pair. This last clause is local, not an embedding into a Folkman-minimal graph.

## 2. Exact signed eight-neighbor census

A signed edge of the link forbids both endpoints taking its sign. Up to relabeling and simultaneous reversal of the two signs:

| Number of link edges | Unsatisfiable unsigned shapes | Unsatisfiable signed shapes | Edge-minimal unsatisfiable signed shapes |
|---|---:|---:|---:|
| 10 | 3 | 5 | 5 |
| 11 | 2 | 8 | 1 |
| 12 | 2 | 12 | 1 |
| Total | 7 | 25 | 7 |

Removing an edge in a signed shape means maintaining all its other signs. Thus the signed primitive classes at 11 and 12 edges live on unsigned supergraphs: ordinary edge deletion cannot be decided from Bikov's unsigned table alone. The seven signed primitive representatives, in the listed edge order, are:

- `01 12 23 34 40 27 36 47 56 57` : `1010000110`
- `01 12 23 34 40 26 27 45 47 56` : `1010010110`
- `01 12 23 34 40 17 36 45 57 67` : `1010010101`
- `01 12 23 34 40 17 26 45 56 57` : `1010011100`
- `01 12 23 34 40 16 17 37 45 46 57` : `11000001110`
- `01 12 23 34 40 07 37 46 56 57` : `1010000101`
- `01 12 23 34 40 07 16 27 35 46 56 57` : `100000011100`

For example, the first row is a K4 whose two opposite edges were replaced by length-three paths, each with alternating signs. Collapsing them forbids 00 on the four pairs of a K2,2, whereas the two remaining opposite edges forbid 11. One zero from each opposite pair is necessary, but every cross pair of zeros is prohibited. In the second row the only two branch vertices have degree four: their paths have lengths 2,2,3,3. They consume all four endpoint states (two equal and two unequal). Thus among eight-neighbor links with exactly two crowded spokes, only this latter link can obstruct, and both its crowded spokes must have triangle-codegree four.

## 3. Replay completeness

Bipartite links always extend by opposite choices on the sides. In a nonbipartite triangle-free graph on at most eight vertices, either it has an induced C5, or its shortest odd cycle is a chordless C7. At most one vertex lies outside C7. To avoid a C5 or a triangle any two of its cycle neighbors must have circular distance two; no three cycle sites are pairwise at distance two. Thus this case is a cycle with a possibly trivial attachment, or a theta, and always extends. The replay therefore fixes vertices 0–4 on a C5 and enumerates all remaining edges, preserving triangle-freeness. Among its 32 sign words the dihedral-and-complement orbits have representatives 0,1,3,5. It intersects exact assignment bitsets; colors have no meaning beyond the forbidden endpoint value. It finds 4/124/8172 colorings at orders 5/6/7, all feasible, and 995,476 colorings in the order-eight marked representation with 750 unsatisfiable, 90 edge-minimal, which quotient as in the table. These raw counts repeat graphs with multiple distinguished pentagons.

```js

function scan(n){
const E=Array.from({length:5},(_,i)=>[i,(i+1)%5]), all=[],row=Array(n).fill(0);
for(const[a,b] of E){row[a]|=1<<b;row[b]|=1<<a;}
for(let a=0;a<n;a++)for(let b=Math.max(5,a+1);b<n;b++)all.push([a,b]);
const N=1<<n,U=(1n<<BigInt(N))-1n,W=Array(n).fill(0n);
for(let t=0;t<N;t++)for(let i=0;i<n;i++)if(t>>i&1)W[i]|=1n<<BigInt(t);
const no=(a,b,s)=>s?W[a]&W[b]:U^(W[a]|W[b]);let count=0,fail=[],critical=[];
function chk(){const k=E.length,C=E.map(([a,b])=>[no(a,b,0),no(a,b,1)]),s=[];
function colors(i,q){if(i===k){count++;if(q)return;const x={e:E.map(z=>z.slice()),s:s.slice()};fail.push(x);for(let z=0;z<k;z++){let r=U;for(let j=0;j<k;j++)if(j!==z)r&=~C[j][s[j]];if(!r)return;}critical.push(x);return;}
for(let u=0;u<2;u++){s[i]=u;colors(i+1,q&~C[i][u]);}}
for(const t of [0,1,3,5]){let q=U;for(let j=0;j<5;j++){s[j]=t>>j&1;q&=~C[j][s[j]];}colors(5,q);}}
function dfs(i){if(i===all.length){chk();return;}const[a,b]=all[i];dfs(i+1);if(row[a]&row[b])return;E.push([a,b]);row[a]^=1<<b;row[b]^=1<<a;dfs(i+1);row[a]^=1<<b;row[b]^=1<<a;E.pop();}
dfs(0);return {count,fail,critical};}
function iso(A,B,signed){
 if(A.e.length!==B.e.length)return false;
 const mat=x=>{const a=Array.from({length:8},()=>Array(8).fill(-1));for(let i=0;i<x.e.length;i++){const[j,k]=x.e[i];a[j][k]=a[k][j]=signed?x.s[i]:0;}return a;};
 const a=mat(A),b=mat(B);
 return (signed?[0,1]:[0]).some(f=>{
 const cand=a.map(ar=>b.flatMap((br,v)=>[0,1].every(z=>ar.filter(x=>x===z).length===br.filter(x=>x===(z^f)).length)?[v]:[]));
 const o=[0,1,2,3,4,5,6,7].sort((u,v)=>cand[u].length-cand[v].length),w=[];
 function dfs(k,m){if(k===8)return true;let u=o[k];for(const v of cand[u])if(!(m>>v&1)&&o.slice(0,k).every(z=>a[u][z]===-1?b[v][w[z]]===-1:b[v][w[z]]===(a[u][z]^f))){w[u]=v;if(dfs(k+1,m|1<<v))return true;}return false;}
 return dfs(0,0);});}
function group(inps,s){const reps=[];for(const x of inps){let p=reps.find(z=>iso(x,z.r,s));if(!p){p={r:x,n:0};reps.push(p);}p.n++;}return reps;}
const tally=(cs)=>cs.reduce((H,{r})=>(H[r.e.length]=(H[r.e.length]??0)+1,H),{});
const low=[5,6,7].map(n=>scan(n).count),here=scan(8), U=group(here.fail,false), C=group(here.critical,true), A=group(here.fail,true);
const out={low,total:here.count,fail:here.fail.length,critical:here.critical.length,unsigned:tally(U),signed:tally(A),irreducible:tally(C),C,U,A};

if (low.some((_,i)=>scan(i+5).fail.length)) throw Error("unexpected small failure");
if (here.count!==995476 || here.fail.length!==750 || here.critical.length!==90)
 throw Error("marked replay mismatch");
console.log({low,total:here.count,fail:here.fail.length,critical:here.critical.length,
 unsigned:tally(U),signed:tally(A),irreducible:tally(C)});
```
