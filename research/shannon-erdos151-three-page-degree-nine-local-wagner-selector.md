# Erdős #151: every K4-free graph with maximum degree nine and at most three triangle pages per edge has a selector
2026-12-22. This extends the degree<=7 theorem in [weighted Hall selector and bipartite-link escape](https://github.com/eliottcassidy2000/math/commit/ba32960b2f341a04ff5021881bfe7f44608ce703) to degrees 8 and 9, for every order. No unrestricted #151 proof is claimed. The proof independently reproduces the two locally Wagner graphs noted at [Erdős Problem a Day](https://erdosproblemaday.com/day/151-k10-the-core-is-locally-wagner), with a smaller direct local-completion enumeration and explicit cyclic colorings, not a borrowed SAT solution. The [Smallwood thesis abstract](https://louis.uah.edu/uah-theses/296/) asserts uniqueness of a locally Möbius-ladder graph; the two actual outputs below are why we do not rely on it.

## 1. Saturated cubic selector cores
Let G be K4-free, maximum degree<=9, every edge occurs in <=3 triangles. Color edges in two colors, ensuring no monochromatic triangle. The triangle hypergraph has variables graph edges and triples graph triangles, maximum variable occurrence 3. Hall holds for any component because every constraint has 3 occurrences. If the component is not cubic (every variable used exactly 3), it has strict Hall on every nonempty clause subset: equality forces all neighboring variables saturated within the subset, isolating a whole cubic component. Thus Hall representatives and the free-sink argument from the cited earlier note color every noncubic component.

A closed cubic triangle-incidence component uses exactly three triangles per edge. Since the ORIGINAL page cap is three, every triangle of G touching an edge of the core is one of its marked triangles (actual induced links on core vertices, not arbitrary projected boundary incidence). At a vertex v in the core graph, its incident edges form a cubic simple triangle-free link: each of those edges has three marked triangles, and any triangle of the link in G would be a K4. The link has even order <=8. If any component of any link is bipartite, the earlier Hall-representative functional direction argument provides an even directed cycle in the strongly connected core. This colors the core. Thus assume every link component nonbipartite: orders<=6 are bipartite (K3,3 at order6), and a nonbipartite link component has >=8 vertices. A cubic triangle-free graph on eight vertices is either bipartite or the Wagner graph M8. Direct degree recursion below checked 840 labeled bipartite and 2520 labeled nonbipartite cubic triangle-free graphs on eight labels, with every nonbipartite graph isomorphic to M8. Hence every vertex of the connected core has exactly eight neighbors and is locally Wagner.

The following independent exhaustive local completion yields exactly the two connected possibilities: Paley graph on 17 vertices, and the Fano anti-incidence flag graph on 21 vertices. Crucially there is no vertex-bound assumption: the search uses a bookkeeping cap of 64 and no branch reaches it. Completeness follows because at each exposed vertex every actual completion of its link corresponds to an injection of the named current neighbors into M8 preserving all already-decided adjacency and nonadjacency. The remaining link slots can be filled either by existing unclosed vertices with undecided adjacency or by new vertices, indistinguishable until assigned. Automorphisms of M8 fix one chosen slot and canonically reduce the known-neighbor injection; newly created names may be reordered freely. Every forced edge/nonedge is recorded, and no valid extension can violate degree8 or the partial link embedding or the three-common-neighbor condition for an edge. When all vertices are closed the connected graph can have no unseen neighbors. A hypothetical connected solution larger than64 would force an overflow branch. Thus zero overflow establishes the finite classification. The replay visits 2077 recursive nodes, 3818 failed completions, max21 vertices, 3 completed labeled charts (two labels of Paley17).

## 2. Explicit two-color selectors
Paley17 has connection differences ±1,±2,±4,±8. Red ±1,±4, blue ±2,±8. The red difference set is sum-free (no sum of two of its elements in the set); multiplication by2 sends it to the blue set. Both are triangle-free.

The Fano flag graph has vertices (i,j) in Z/7 × {0,1,2}, representing flag point i on line i+2^j{0,1,3}, coordinates mod7. Two flags (i,j),(k,l) are adjacent iff each point is off the other's line. Red edge orbit types (j,l;d=k-i) with j<=l and d mod7 are:
 (0,0;±2), (0,1;6), (0,2;5), (1,1;±3), (1,2;4).
All other edges blue. This is translation invariant under the seven-cycle of points, though no coloring invariant under the entire regular semidirect group Z7⋊Z3 exists (16 partitions of four inverse-pair connection types, zero solutions). Direct enumeration checks 84 triangles, none monochromatic, with only five red orbit types. The orbit selector has 144 valid masks in its 12-bit quotient; five red types suffice.

Color each cubic core by its identified coloring, and each noncubic component by Hall. Distinct triangle-incidence components share no edge variables. Add all edges lying in no triangle red. The red graph is triangle-free and meets all maximal cliques of G (maximal edges are precisely untriangulated edges, and every triangle has a red edge). Thus any independent set in red is safe in G; it has size at least H(n). This proves #151 in the stated class, all orders. It does not extend automatically to projected cubic cores when an original edge has additional unmarked triangles, since the marked link might not be induced.

## 3. Reproducible classification core (JavaScript)
```js
const CAP=64;const W=(i,j)=>i!==j&&([1,4,7].includes((j-i+8)%8));const autos=[];
for(let s of [-1,1])for(let t=0;t<8;t++)autos.push(Array.from({length:8},(_,i)=>(s*i+t+8)%8));
let A=Array.from({length:CAP},()=>new Int8Array(CAP).fill(-1));for(let i=0;i<CAP;i++)A[i][i]=0;
let n=9,closed=new Uint8Array(CAP),deg=new Uint8Array(CAP),trail=[];
function set(i,j,v){let old=A[i][j];if(old!==-1)return old===v;A[i][j]=A[j][i]=v;trail.push([i,j]);if(v===1){deg[i]++;deg[j]++;if(deg[i]>8||deg[j]>8)return false}return true}
function undo(mark){while(trail.length>mark){let [i,j]=trail.pop();if(A[i][j]===1){deg[i]--;deg[j]--}A[i][j]=A[j][i]=-1}}
for(let i=1;i<=8;i++)set(0,i,1);for(let i=1;i<=8;i++)for(let j=i+1;j<=8;j++)set(i,j,+W(i-1,j-1));closed[0]=1;
let nodes=0,maxN=9,overflow=0,sols=[],prunes=0;
function embed(K,callback,stopFirst=false){
 let map=new Int8Array(K.length).fill(-1),used=0;
 function rec(k){
  if(k===K.length){
   if(K.length>1)for(let auto of autos){if(auto[0]!==0)continue;let smaller=false;
    for(let i=0;i<K.length;i++){if(auto[map[i]]<map[i]){smaller=true;break}if(auto[map[i]]>map[i])break}
    if(smaller)return false}
   return callback(map)}
  for(let p=0;p<8;p++){if(k===0&&p!==0)break;if(used>>p&1)continue;let ok=true;
   for(let j=0;j<k;j++){let t=A[K[j]][K[k]];if(t!==-1&&t!==+W(map[j],p)){ok=false;break}}
   if(!ok)continue;map[k]=p;used|=1<<p;let r=rec(k+1);used^=1<<p;if(stopFirst&&r)return true}
  return false}
 return rec(0)}
function feasible(){
 for(let i=0;i<n;i++){if(deg[i]>8)return false;if(closed[i])continue;let K=[];
  for(let j=0;j<n;j++)if(A[i][j]===1)K.push(j);
  if(K.length>=3&&!embed(K,()=>true,true))return false;
  for(let j of K){if(j<i)continue;let c=0;for(let z=0;z<n;z++)if(A[i][z]===1&&A[j][z]===1)c++;if(c>3)return false}}
 return true}
function dfs(){
 nodes++;maxN=Math.max(maxN,n);let v=-1;
 for(let i=0;i<n;i++)if(!closed[i]&&(v===-1||deg[i]>deg[v]))v=i;
 if(v===-1){sols.push(Array.from({length:n},(_,i)=>Array.from(A[i].slice(0,n))));return}
 let K=[],C=[];for(let i=0;i<n;i++)if(i!==v){if(A[v][i]===1)K.push(i);else if(A[v][i]===-1&&!closed[i]&&deg[i]<8)C.push(i)}
 embed(K,map=>{let slots=Array(8).fill(-1);for(let i=0;i<K.length;i++)slots[map[i]]=K[i];let empty=[];
  for(let p=0;p<8;p++)if(slots[p]===-1)empty.push(p);
  function fill(k){if(k===empty.length){let mark=trail.length,ok=true;
    for(let p=0;p<8&&ok;p++){let x=slots[p];ok=set(v,x,1);for(let q=0;q<p&&ok;q++)ok=set(x,slots[q],+W(p,q))}
    if(ok)for(let i=0;i<n&&ok;i++)if(i!==v&&!slots.includes(i))ok=set(v,i,0);
    if(ok&&feasible()){closed[v]=1;dfs();closed[v]=0}else prunes++;undo(mark);return}
   let p=empty[k];for(let x of C){if(slots.includes(x))continue;let good=true;
    for(let q=0;q<8;q++)if(slots[q]>=0){let val=A[x][slots[q]];if(val!==-1&&val!==+W(p,q)){good=false;break}}
    if(!good)continue;slots[p]=x;fill(k+1);slots[p]=-1}
   if(n>=CAP){overflow++;return}slots[p]=n++;fill(k+1);n--;slots[p]=-1}
  fill(0);return false})
}
dfs();
if(nodes!==2077||prunes!==3818||maxN!==21||overflow!==0||String(sols.map(s=>s.length))!=="21,17,17")throw Error("classification");
```
The three isomorphism maps from the above output charts to the explicit hosts (Fano flags ordered by j then i, Paley integers) are:
```
[0,2,11,5,9,20,19,18,13,15,14,8,4,7,16,17,3,12,1,6,10]
[0,1,9,13,15,16,8,4,2,5,3,10,14,11,7,12,6]
[0,1,2,4,8,16,15,13,9,14,10,3,5,6,11,12,7]
```
Check that each is a bijection and every decided pair equals the host adjacency; then check literal red masks above on every triangle. This is stronger than an isomorphism count and needs no graph library. The cubic 8-vertex link enumeration is elementary degree recursion: process labels in order, choose 3-currentDegree neighbors from larger labels with degree<3, reject a newly created triangle, and test bipartite or isomorphism to M8 at closure. The finite result 840+2520 can alternatively be replaced by the standard classification of cubic triangle-free graphs on 8 vertices.

## 4. Next target
Degree10 permits Petersen links and mixed nonbipartite cubic links on 8 or10 vertices; the exact local closure can now be extended with more link types or replaced by an even-circuit certificate that works regardless of the global host. The local Page-3 selector condition is not the unrestricted vertex clique-transversal conjecture.
