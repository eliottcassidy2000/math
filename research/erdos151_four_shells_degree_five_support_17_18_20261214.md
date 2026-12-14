# Exact support ceilings at widths 17 through 24

**Finite results.** The largest triangle-free, K₂,₃-free graph on 17 vertices has 41 edges. The degree-five obstruction at 42 compresses to four root-label charts, independently of [the 126-chart proof](https://github.com/eliottcassidy2000/math/blob/61fc086696dfed5da1e104a366c59843c2cf2163/research/erdos151_exact_support_width_17_20261214.md). At 18 vertices, **44 edges are attainable at maximum degree five**, and 45 is impossible at that maximum degree. The addendum below closes the maximum-degree-six case as well, proving the exact 18-site ceiling of 44.

## Four root charts at each width

Use the [Clebsch XOR and label archive](https://github.com/eliottcassidy2000/abstract-structures/blob/ec4b3da8d5571ffea1b4225d73697cd42ae97fc4/abstract-concepts/open-wedge-constraint-matching/clebsch-extension-rigidity.md). Root at v. Its neighbors A are independent. Every other site has zero, one, or two neighbors in A; two-label sets cannot repeat or their two A sites would share three common neighbors, including v. Given the pair-label bank, the singleton multiplicities are forced by the target degrees of the A sites. The remaining unlabelled sites have empty support. Only disjoint labels may be joined inside the outer shell.

At width 17 a 42-edge graph of maximum degree at most five has one degree-four site and sixteen degree-five sites. Root at its degree-four site. There are 16 incidences across the four first-shell sites into 12 outer sites. Hence at least four and at most six pair labels; up to permuting the four labels, the pair-label bank misses two edges meeting, two disjoint edges, one edge, or no edge in K₄. The exact inner-degree recursion visits respectively 103, 233, 173, and 267 states, with no completion. Maximum degree six and above at 42 was already excluded by [the earlier reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/c46bb7d7f505592d33474d80a0acc763c76f7d6c/abstract-concepts/open-wedge-constraint-matching/seventeen-parent-support-ceiling.md). Clebsch plus a leaf gives 41; splitting a Clebsch vertex also gives 41.

At width 18 a 45-edge graph of maximum degree at most five would be five-regular. A root has five neighbors and 12 outer sites, with 20 incidences between them. Thus the pair-label bank has eight, nine or ten pair labels. Up to relabeling, the complement in K₅ again has either two meeting edges, two disjoint edges, a single edge, or no edges. The same recursion visits 169, 229, 508, and 559 states and finds no completion. The 44-edge witness below has sixteen degree-five vertices and two degree-four vertices.

At each recursive state, choose an unfinished outer site with the fewest candidate sets for its required residual degree. Enumerate all those sets. Before each edge xy is installed, exclude a triangle via A[x]∩A[y] and exclude any new third common neighbor at a pair whose codegree would change. A later edge could not repair any rejected incidence. Once the chosen vertex's degree slots are full, the recursion no longer changes its neighborhood.

## A split-root extension formula

Let H be a triangle-free graph in which every nonedge has exactly two common neighbors, and split a vertex v into adjacent v₁,v₂, partitioning its d neighbors into shores of sizes ℓ and d−ℓ. The split is still triangle-free and K₂,₃-free. An old pair loses a common neighbor exactly when it consists of opposite-shore neighbors of v. A new vertex outside the retained split graph can attach to at most two sites: among old sites the only legal pairs are opposite-shore pairs, which form a bipartite graph; and v₁,v₂ are adjacent, while each is adjacent to one endpoint of any opposite-shore pair.

If the exterior vertices themselves must be independent, there are exactly
```
M = ell*(d-ell) + d + 2*(|V(H)|-1-d)
```
available two-contact places, counted with multiplicity. The old opposite-shore pairs contribute ℓ(d−ℓ), and each old neighbor paired with the other split site contributes one. For a former nonneighbor x of v its two common neighbors with v divide across the two shores. They give total remaining capacity two across the pairs (v₁,x),(v₂,x), even when both units lie on the same pair. Taking any available places as independent degree-two exterior sites is legal, because every pair of old endpoints gains at most its remaining allowance and each new site has only two neighbors. Any additional exterior sites can be leaves. Hence the exact maximum number of added edges with t independent exterior sites is `min(2t,t+M)`. For a 2+3 split of Clebsch, M=31; the 44-edge 18-site witness below therefore does **not** contain an induced split Clebsch on 17 sites.

## Replay

The 44-edge graph is specified by its 18 adjacency masks in zero-based label order. Directly test symmetry, no loops, 44 edges, the degree cap, and the common-neighbor limit. Separately replay the two four-chart exclusions.

```js
{
function solve17(){
const n=17, w=4,P=[];for(let i=0;i<w;i++)for(let j=i+1;j<w;j++)P.push((1<<i)|(1<<j));
const pc=new Uint8Array(1<<n);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const lo=x=>31-Math.clz32(x&-x);
const perm=[];for(let a=0;a<w;a++)for(let b=0;b<w;b++)for(let c=0;c<w;c++)for(let d=0;d<w;d++)if(new Set([a,b,c,d]).size===4)perm.push([a,b,c,d]);
const pm=perm.map(q=>P.map(m=>P.indexOf(q.reduce((z,j,i)=>z|((m>>i&1)<<j),0))));
const report=[];
for(let mask=0;mask<64;mask++){
 const k=pc[mask];if(k<4)continue;
 if(pm.some(q=>q.reduce((z,j,i)=>z|((mask>>i&1)<<j),0)<mask))continue;
 const S=P.filter((_,i)=>mask>>i&1);
 for(let i=0;i<w;i++)for(let j=S.filter(x=>x>>i&1&&pc[x]===2).length;j<4;j++)S.push(1<<i);
 while(S.length<12)S.push(0);
 if(S.length!==12)throw Error("labels");
 const A=new Int32Array(n),D=new Int8Array(n);D.fill(5);D[0]=4;
 const add=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;D[i]--;D[j]--;};
 const del=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;D[i]++;D[j]++;};
 for(let i=1;i<=4;i++)add(0,i);
 for(let i=0;i<12;i++)for(let j=0;j<4;j++)if(S[i]>>j&1)add(i+5,j+1);
 if(D.slice(0,5).some(x=>x))throw Error("root shell");
 const compatible=new Int32Array(n);
 for(let i=5;i<n;i++)for(let j=i+1;j<n;j++)if(!(S[i-5]&S[j-5])){compatible[i]|=1<<j;compatible[j]|=1<<i;}
 let nodes=0;
 function can(i,j){
  if(A[i]&A[j])return false;
  for(let x=A[i];x;x&=x-1)if(pc[A[lo(x)]&A[j]]>=2)return false;
  for(let x=A[j];x;x&=x-1)if(pc[A[lo(x)]&A[i]]>=2)return false;
  return true;
 }
 const Q=[[]];for(let a=0;a<=12;a++){Q[a]=[];for(let b=0;b<=a;b++)Q[a][b]=b===0||a===b?1:Q[a-1][b-1]+Q[a-1][b];}
 function dfs(){
  nodes++;
  let act=0;for(let i=5;i<n;i++)if(D[i])act|=1<<i;
  if(!act)return [...A];
  let best=0,T=0,score=Infinity,short=0;
  for(let m=act;m;m&=m-1){
   const i=lo(m);let v=0;
   for(let q=compatible[i]&act&~A[i];q;q&=q-1){const j=lo(q);if(can(i,j))v|=1<<j;}
   const s=pc[v];if(s<D[i])return null;
   const z=Q[s][D[i]];
   if(z<score||z===score&&D[i]>short){best=i;T=v;score=z;short=D[i];}
  }
  function choose(q,k){
   if(k===0)return dfs();
   while(pc[q]>=k){
    const j=lo(q);q&=q-1;
    if(!can(best,j))continue;
    add(best,j);const ans=choose(q,k-1);del(best,j);if(ans)return ans;
   }
   return null;
  }
  return choose(T,D[best]);
 }
 const ans=dfs();report.push({mask,labels:S,nodes,ans});
}
return report;
}
const result=solve17();if(result.length!==4||result.some(x=>x.ans)||String(result.map(x=>x.nodes))!=="103,233,173,267")throw Error(JSON.stringify(result));
}
{
function solve18regular(){
const n=18, w=5,P=[];for(let i=0;i<w;i++)for(let j=i+1;j<w;j++)P.push((1<<i)|(1<<j));
const pc=new Uint8Array(1<<n);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const lo=x=>31-Math.clz32(x&-x);
const perm=[];function pp(q){if(q.length===w){perm.push(q);return;}for(let j=0;j<w;j++)if(!q.includes(j))pp([...q,j]);}pp([]);
const pm=perm.map(q=>P.map(m=>P.indexOf(q.reduce((z,j,i)=>z|((m>>i&1)<<j),0))));
const report=[];
for(let mask=0;mask<(1<<P.length);mask++){
 const k=pc[mask];if(k<8)continue;
 if(pm.some(q=>q.reduce((z,j,i)=>z|((mask>>i&1)<<j),0)<mask))continue;
 const S=P.filter((_,i)=>mask>>i&1);
 for(let i=0;i<w;i++)for(let j=S.filter(x=>x>>i&1&&pc[x]===2).length;j<4;j++)S.push(1<<i);
 while(S.length<12)S.push(0);
 if(S.length!==12)throw Error("labels");
 const A=new Int32Array(n),D=new Int8Array(n);D.fill(5);D[0]=5;
 const add=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;D[i]--;D[j]--;};
 const del=(i,j)=>{A[i]^=1<<j;A[j]^=1<<i;D[i]++;D[j]++;};
 for(let i=1;i<=5;i++)add(0,i);
 for(let i=0;i<12;i++)for(let j=0;j<w;j++)if(S[i]>>j&1)add(i+6,j+1);
 if(D.slice(0,6).some(x=>x))throw Error("root shell");
 const compatible=new Int32Array(n);
 for(let i=6;i<n;i++)for(let j=i+1;j<n;j++)if(!(S[i-6]&S[j-6])){compatible[i]|=1<<j;compatible[j]|=1<<i;}
 let nodes=0;
 function can(i,j){
  if(A[i]&A[j])return false;
  for(let x=A[i];x;x&=x-1)if(pc[A[lo(x)]&A[j]]>=2)return false;
  for(let x=A[j];x;x&=x-1)if(pc[A[lo(x)]&A[i]]>=2)return false;
  return true;
 }
 const Q=[[]];for(let a=0;a<=12;a++){Q[a]=[];for(let b=0;b<=a;b++)Q[a][b]=b===0||a===b?1:Q[a-1][b-1]+Q[a-1][b];}
 function dfs(){
  nodes++;
  let act=0;for(let i=6;i<n;i++)if(D[i])act|=1<<i;
  if(!act)return [...A];
  let best=0,T=0,score=Infinity,short=0;
  for(let m=act;m;m&=m-1){
   const i=lo(m);let v=0;
   for(let q=compatible[i]&act&~A[i];q;q&=q-1){const j=lo(q);if(can(i,j))v|=1<<j;}
   const s=pc[v];if(s<D[i])return null;
   const z=Q[s][D[i]];
   if(z<score||z===score&&D[i]>short){best=i;T=v;score=z;short=D[i];}
  }
  function choose(q,k){
   if(k===0)return dfs();
   while(pc[q]>=k){
    const j=lo(q);q&=q-1;
    if(!can(best,j))continue;
    add(best,j);const ans=choose(q,k-1);del(best,j);if(ans)return ans;
   }
   return null;
  }
  return choose(T,D[best]);
 }
 const ans=dfs();report.push({mask,labels:S,nodes,ans});
}
return report;
}
const result=solve18regular();if(result.length!==4||result.some(x=>x.ans)||String(result.map(x=>x.nodes))!=="169,229,508,559")throw Error(JSON.stringify(result));
}
{
const A=[30,1633,6529,24737,98625,137226,155666,229388,132628,43266,86274,82468,42020,70216,35912,21136,11408,480];
const pc=x=>x.toString(2).replaceAll("0","").length;
if(A.reduce((z,x)=>z+pc(x),0)!==88||Math.max(...A.map(pc))!==5)throw Error("witness edges");
for(let i=0;i<A.length;i++){
 if(A[i]>>i&1)throw Error("loop");
 for(let j=i+1;j<A.length;j++){
  const x=A[i]>>j&1,y=A[j]>>i&1,z=pc(A[i]&A[j]);
  if(x!==y||z>2||x&&z)throw Error("forbidden configuration");
 }
}
}
```


## The unrestricted 18-site ceiling is 44

The 44-edge witness is globally extremal, not only optimal at maximum degree five. Suppose there are at least 45 edges.

* At maximum degree at least seven, root at a maximum-degree vertex with independent neighborhood. If its degree is seven, the ten outer sites induce at most 17 edges; allowing two root-neighbor labels per outer site gives at most 7+20+17=44. For root degree Δ≥8 the outer shell has at most nine sites and hence at most 14 edges, giving at most 48−Δ≤40. These outer ceilings are the [previous small-width bounds](https://github.com/eliottcassidy2000/math/blob/181e191303fadd66df465c9ae6bc76f5ca2fa27b/research/erdos151_small_support_9_10_11_hand_ceilings_20261214.md).
* At maximum degree six, delete edges not meeting a chosen degree-six root until exactly 45 remain. Every site must now have degree at least four, since deleting it leaves a 17-site chart with at most 41 edges. The root has six independent neighbors and eleven outer sites. At most 20 edges lie in those outer sites, so the total label incidence is at least 19. Thus there are between eight and eleven pair labels, distinct as before. The [standalone C++ replay](https://github.com/eliottcassidy2000/math/blob/0ea5044e2f355004cca6f2f895a413bb9e31b486/04-computation/support_shell_exact_18_20261214.cpp) takes pair-label banks up to permutations of the six labels, and singleton multiplicities up to the stabilizer of each bank. Unlabelled sites are then fixed. It excludes all **896** banks, calling the inner recursion **277,341** times. Compile with `g++ -std=c++20 -O3 support_shell_exact_18_20261214.cpp -o support` and run `./support 45`.

The inner search adds only edges preserving the forbidden-subgraph constraints and each upper degree cap. It also keeps the lower residual degree at each vertex: at least four in the full chart, and at least e(B)−17 inside the eleven-site outer chart since its vertex deletion has order ten. After choosing all not-yet-fixed edges from a site, remove that site from the active pool. If the sum of the other sites' current available degree capacities is T, choosing k edges at the removed site leaves at most T−k capacity for edges still to be placed. This justifies the degree-sum pruning without assuming the outer graph is regular. Maximum degree five was handled by the four charts above.

## Two larger witnesses and an exact extension spectrum of this core

Use the displayed 44-edge witness with its zero-based labels. Its graph of eligible parent pairs consists of the nonedges with common-neighbor count at most one. The only triples in that graph are {0,17,j}, for 9≤j≤16, and there is no eligible four-clique. In this host the pair {0,17} has codegree zero, so it can be used twice. Thus a new vertex attached to {0,9,17} gives **47 edges on 19 sites**. Two distinct nonadjacent new vertices attached to {0,9,17} and {0,10,17} give **50 on 20**. The two newcomers share exactly their parents 0 and 17. The 19-site construction is extremal by the next section. The 20-site construction is only a lower bound; a different chart attains 52, as shown below.

More generally this particular 18-site core has five nonedges with codegree zero and 36 with codegree one, for 46 available common-neighbor slots. For t independent added sites the exact maximum of new edges is
```
max_{0 <= z <= min(t,2)} [ t + 2z + min(t−z,46−3z) ].
```
Here z is the number of three-contact additions; they must use distinct triples and each spends one slot at {0,17}, so z≤2. Each triple consumes three slots. A two-contact addition consumes one, and unused sites can be leaves. After fixing up to two distinct triples, every remaining pair slot can be spent independently on two-contact additions: different new neighborhoods then share at most two old vertices. Thus the upper bound is attained. This is an exact induced-core extension result, not a general edge ceiling at larger widths.


## The unrestricted 19-site ceiling is 47

A 48-edge chart on 19 sites must have maximum degree six or seven. At maximum degree at most five, the degree sum is at most 95. At maximum degree eight, use a root, its independent first shell, and the ten remaining sites: 8+20+17=45 edges at most. Higher root degrees leave nine or fewer outer vertices, giving at most 14 edges inside that shell and still less in total. For an alleged graph with at least 48 and maximum degree six or seven, delete edges away from the chosen root until exactly 48 remain. Since the 18-site ceiling is 44, every vertex of the resulting chart has degree at least four.

Use the same [root-shell replay](https://github.com/eliottcassidy2000/math/blob/0ea5044e2f355004cca6f2f895a413bb9e31b486/04-computation/support_shell_exact_18_20261214.cpp). At root degree six the outer width is twelve, with ceiling 24 and one-deletion ceiling 20. At root degree seven the outer width is eleven, with ceiling 20 and one-deletion ceiling 17. These known small-width ceilings supply the label-incidence threshold and the inner lower-degree cut. The two independent compilations give:

```sh
g++ -O3 -std=c++20 -DORDER=19 -DDEG=6 -DUPPER=24 -DPREV=44 -DOUTERPREV=20 support_shell_exact_18_20261214.cpp -o support19_6
./support19_6 48
# excluded 48 charts 8142 nodes 45467465

g++ -O3 -std=c++20 -DORDER=19 -DDEG=7 -DUPPER=20 -DPREV=44 -DOUTERPREV=17 support_shell_exact_18_20261214.cpp -o support19_7
./support19_7 48
# excluded 48 charts 913 nodes 84901
```

Together with the explicit extension of the 44-edge chart, this gives the exact values 41, 44, 47 on widths 17, 18, 19. The certificate concerns triangle-free, K₂,₃-free support graphs; no transfer to an unrestricted marked host is assumed.


## The unrestricted 20-site ceiling is 52

The upper bound no longer needs an enumerator. In any triangle-free, K₂,₃-free graph of order n, minimum degree δ and maximum degree Δ, take a maximum-degree vertex. Its Δ neighbors are independent, and each has at least δ−1 other contacts. Across the remaining n−1−Δ sites the root codegree cap gives at most two contacts per site. Therefore
```
Delta*(delta+1) <= 2(n-1).
```
At 53 or more edges on 20 sites, deleting any vertex leaves at most 47 edges by the exact 19-site ceiling. Thus δ≥6 and Δ≥6, contradicting 42>38. The same inequality shows that any 52-edge extremizer has δ≥5 and Δ≤6, hence exactly four degree-six sites and sixteen degree-five sites.

For sharpness, here is a 52-edge witness in adjacency-mask notation with zero-based site labels:
```
126, 1921, 30721, 100481, 168193, 401921, 607233, 667658, 337938, 622626, 38978, 525580, 263316, 33188, 426052, 26136, 131912, 82096, 545056, 264896
```
The [root-shell replay](https://github.com/eliottcassidy2000/math/blob/0ea5044e2f355004cca6f2f895a413bb9e31b486/04-computation/support_shell_exact_18_20261214.cpp), compiled with `-DORDER=20 -DDEG=6 -DUPPER=27 -DPREV=47 -DOUTERPREV=24`, finds it after 12,203 label banks and 4,245 calls to the inner search. To verify the witness, use the following shorter replay, which also tests an added site over {4,9,11} and thereby gives **55 on 21 sites**.

```js
const A=[126,1921,30721,100481,168193,401921,607233,667658,337938,622626,38978,525580,263316,33188,426052,26136,131912,82096,545056,264896];
function verify(A,expect){
 const pc=x=>x.toString(2).replaceAll("0","").length;
 if(A.reduce((z,x)=>z+pc(x),0)!==2*expect)throw Error("edge count");
 for(let i=0;i<A.length;i++){
  if(A[i]>>i&1)throw Error("loop");
  for(let j=i+1;j<A.length;j++){
   const x=A[i]>>j&1,y=A[j]>>i&1,z=pc(A[i]&A[j]);
   if(x!==y||z>2||x&&z)throw Error("forbidden pair");
  }
 }
}
verify(A,52);
const T=[4,9,11],n=A.length;
A.push(T.reduce((x,i)=>x|1<<i,0));
for(const i of T)A[i]|=1<<n;
verify(A,55);
```
The exact sequence is therefore 41, 44, 47, 52 on widths 17–20. At width 21 the same root inequality and vertex deletion show at most 57: 58 would require δ≥6, Δ≥6 and 42≤40. The final addendum sharpens that bracket to the exact value 56.


## The unrestricted 21-site ceiling is 56

If a 21-site chart had at least 57 edges, deleting a site leaves at most 52 edges by the just-proved 20-site ceiling. Hence its minimum degree is at least five. The maximum-root inequality gives Δ≤floor(40/6)=6, while the average degree at 57 edges forces Δ≥6. Keep a degree-six root and delete edges away from it until there are exactly 57; the minimum-degree bound of five still applies. Its outer shell has 14 sites and at most 31 edges, or at most 27 after one outer-site deletion, by the small-width ceilings.

The same [standalone C++ search](https://github.com/eliottcassidy2000/math/blob/0ea5044e2f355004cca6f2f895a413bb9e31b486/04-computation/support_shell_exact_18_20261214.cpp) therefore suffices for the only case:
```sh
g++ -O3 -std=c++20 -DORDER=21 -DDEG=6 -DUPPER=31 -DPREV=52 -DOUTERPREV=27 support_shell_exact_18_20261214.cpp -o support21
./support21 57
# excluded 57 charts 16328 nodes 3894802
```
For the lower bound, start from the 55-edge graph in the preceding section, with vertex 20 attached to {4,9,11}. Remove {0,6} and {14,15}, and add {1,14}, {6,13}, {14,20}. The resulting 56-edge graph passes the following direct check.

```js
const A=[62,18305,30721,100481,1216769,401921,615424,667658,337938,1671202,38978,1574156,263316,33252,1441862,9752,131912,82096,545056,264896,18960];
const pc=x=>x.toString(2).replaceAll("0","").length;
if(A.reduce((a,b)=>a+pc(b),0)!==112)throw Error("edge count");
for(let i=0;i<A.length;i++){
 if(A[i]>>i&1)throw Error("loop");
 for(let j=i+1;j<A.length;j++){
  const x=A[i]>>j&1,y=A[j]>>i&1,c=pc(A[i]&A[j]);
  if(x!==y||c>2||x&&c)throw Error("forbidden pair");
 }
}
```
Thus the exact values on widths 17–21 are 41, 44, 47, 52, 56. The key recurrence is deletion to certify a minimum degree, the two-hop label bound to control the maximum degree, then either a contradiction or a small set of root-shell types. These remain support-chart ceilings rather than a host theorem for marked #151.


## Widths 22 through 24: extend twice, then use a dihedral chart

The exact next three values are **61, 66, 72**.

* To rule out 62 edges at width 22, reduce to exactly 62 by deleting edges. Deleting any vertex then leaves at most 56 edges, so δ≥6. The root inequality forces Δ≤6, making the graph six-regular and giving 66 edges, a contradiction. The analogous width-23 argument excludes 67: the width-22 ceiling gives δ≥6, the root inequality forces Δ≤6, and six-regularity would give 69 edges.
* For the witnesses, extend the 56-edge chart first at the five parents {0,10,16,18,20}, then at {3,5,6,12,20}, without joining the two new sites. The resulting 61- and 66-edge graphs pass the same direct codegree replay.
* At width 24, 73 edges would force δ≥7 by vertex deletion and the 66-edge ceiling, contradicting Δ(δ+1)≤46. A 72-edge graph has a short construction on two copies of Z/12: put antipodal edges inside each copy, and join the first-copy site i to the second-copy site j exactly when j−i is in R={0,1,2,4,9}. It is the Cayley graph on the dihedral group of order 24 with the half-turn and the five reflections labeled by R.

Here is the construction check without a search. R has no two residues six apart, and its ordered nonzero differences have multiplicity two except at 6, where the multiplicity is zero. Thus an antipodal pair has no common neighbor, any other same-copy pair has exactly two, and a cross pair has common neighbors precisely when its offset lies six away from R. In the latter case it has two, is not adjacent, and the two possible common neighbors are its respective antipodes. Every site has degree six. This also explains the deficit graph: the zero-codegree nonedges form six disjoint squares, and there are no codegree-one nonedges. In particular this 24-site witness has diameter three, not two. It lies outside the diameter-two census in [Devillers et al., Triangle-Free Graphs with Diameter 2](https://arxiv.org/abs/2406.00246) despite sharing its local codegree restriction.

```js
const A=[62,18305,30721,100481,1216769,401921,615424,667658,337938,1671202,38978,1574156,263316,33252,1441862,9752,131912,82096,545056,264896,18960];
function extend(A,P){
 const n=A.length;
 A.push(P.reduce((x,i)=>x|1<<i,0));
 for(const i of P)A[i]|=1<<n;
}
function verify(A,m){
 const pc=x=>x.toString(2).replaceAll("0","").length;
 if(A.reduce((s,a)=>s+pc(a),0)!==2*m)throw Error("edges");
 for(let i=0;i<A.length;i++){
  if(A[i]>>i&1)throw Error("loop");
  for(let j=i+1;j<A.length;j++){
   const x=A[i]>>j&1,y=A[j]>>i&1,c=pc(A[i]&A[j]);
   if(x!==y||c>2||x&&c)throw Error("pair");
  }
 }
}
extend(A,[0,10,16,18,20]);verify(A,61);
extend(A,[3,5,6,12,20]);verify(A,66);
const D=new Array(24).fill(0),R=[0,1,2,4,9];
function add(i,j){D[i]|=1<<j;D[j]|=1<<i;}
for(let i=0;i<12;i++){
 add(i,(i+6)%12);add(i+12,(i+6)%12+12);
 for(const a of R)add(i,12+(i+a)%12);
}
verify(D,72);
```

Thus widths 17 through 24 have exact ceilings 41, 44, 47, 52, 56, 61, 66, 72. At width 25 the same deletion/degree argument excludes 78 (it would force six-regularity and therefore 75 edges), while the displayed 24-site graph permits an extra two-contact site along any one of its deficit edges. This alone gives 74–77 there, not an exact ceiling. As throughout, none of these claims concerns the realization of optimal support charts inside a marked #151 host.
