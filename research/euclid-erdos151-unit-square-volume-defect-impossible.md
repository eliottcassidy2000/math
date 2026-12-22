# No unit square-volume defect in a fully pinched component of Erdős #151

Use the cubic triangle-free module graph and exact return compiler of [Shannon](https://github.com/eliottcassidy2000/math/blob/48776effc522bf8ae8f0f7e9d431fb903a8abee5/research/shannon-erdos151-three-incidence-overlap-tight-ladder.md). For a square-connected cluster with s squares and v vertices set a=2s+2-v. This is nonnegative. **Theorem: a is never 1 in the physical fully pinched geometry.** In particular, every cost-two cluster in the mixed-cover inequality is an overlap-tight ladder meeting pentagons in exactly four incidences. This is not a proof of unrestricted #151.

## Geometry
Order the distinct squares by shared-edge adjacency. The deficit is the sum over additions of two minus the number of new vertices. (A square sharing just a vertex shares an incident edge by cubic degree.) If a=1 there is exactly one addition of one new vertex, every other addition contributing two. Before that exceptional addition one has a ladder: each attachment uses an edge whose endpoints still have free ports and hence an end rung. At the exceptional addition the new vertex d connects old endpoints u,w of an old two-edge path u-v-w. Both old endpoints already have degree at least two in the square union and need one new edge to d. Neither can acquire an additional old-old edge; therefore the path already exists. Only a one- or two-square ladder has such two free ports with a length-two path. One square yields K2,3 with its three squares on five vertices, already giving deficit at least three. The two-square case yields precisely the cube with one vertex deleted. Its three ports are independent, prohibiting any further two-new-vertex attachment. (Parmenides independently obtained this core for the three-incidence case.)

Each pair of the three cube ports has a path of length two in the core. Their exterior neighbors are distinct, since coincidence makes another square joining the cluster. Among those three exterior neighbors the induced graph is triangle-free and hence has, up to the S3 port symmetry, zero, one, or two edges. This completely classifies the marked one-neighbor collars even without bounding the pentagon incidence count. Any remaining outer stubs can be given distinct fresh leaf endpoints for the capacity replay. In the actual host their far endpoints may identify, but the edges are distinct, since all edges between already named vertices were retained. Each internal core edge-site has all four high neighbors and all four ordinary low candidates exact. The potential additional high adjacency between the far leaf endpoints is irrelevant to the core's high neighbors.

## Exact replay
With the same actual/opposite matching rule, each return i→v→f→x forces adjacency ix. At a core edge-site the number of distinct novel forced neighbors, after removing high neighbors plus the known lows, cannot exceed one extra center plus the multiplicity rebate for duplicated low candidates. Enumerate the bits on each marked seam. This uses only the degree-nine capacity restriction; no K4 or page tests.
 
```js
function replay(extra){
const E=[[0,1],[1,2],[3,4],[4,5],[0,3],[1,4],[2,5],[0,6],[2,6],[3,7],[5,8],[6,9],...extra];
const K=E.length;
let N=10,deg=Array(N).fill(0);
for(let [u,v]of E){deg[u]++;deg[v]++}
let ext=N;for(let u=0;u<N;u++)for(let j=deg[u];j<3;j++)E.push([u,ext++]);
const A=Array.from({length:ext},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
const H=E.map((e,i)=>new Set(E.flatMap((f,j)=>i!==j&&e.some(u=>f.includes(u))?[j]:[])));
let hist={},surv=[];
for(let mask=0;mask<2**K;mask++){
 let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set);
 for(let g=0;g<K;g++){
 let[u,v]=E[g],p=A[u].filter(i=>i!==g),q=A[v].filter(i=>i!==g);M[g]={};O[g]={};
 for(let k=0;k<2;k++){let a=p[k],b=q[k^((mask>>g)&1)],c=q[k^1^((mask>>g)&1)];M[g][a]=b;M[g][b]=a;O[g][a]=c;O[g][c]=a;L[a].push(b);L[b].push(a);}
 }
 for(let v=0;v<K;v++)for(let i of H[v]){let f=O[v][i];if(f>=K||f===undefined)continue;let x=M[f][v];if(x===undefined||x===i)continue;R[i].add(x);R[x].add(i)}
 let bad=-1;for(let i=0;i<9;i++){let U=new Set(L[i]);if(L[i].length!==4)throw Error('incomplete');let novel=[...R[i]].filter(x=>!H[i].has(x)&&!U.has(x)).length;if(novel>1+4-U.size){bad=i;break}}
 if(bad<0)surv.push(mask);else hist[bad]=(hist[bad]??0)+1;
}
return {K,hist,surv};}
console.log([replay([]),replay([[7,8]]),replay([[7,8],[8,9]])]);
```

With respectively 12, 13, 14 matching bits, the first violated edge has index 0 or 1, counts (4080,16), (8160,32), (16320,64). No survivors among 28,672 charts. The cube-minus-vertex branch is entirely excluded, not just the case with a single three-incidence pentagon.

Combining [Kaczynski's i>=3](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624), Shannon's mixed-cover inequality and [Littlewood's small cluster exclusions](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2), the only local contribution a+i-2=2 comes from a ladder of at least three squares with exactly four pentagon incidences. Non-volume-tight clusters always contribute >=3. The next target is the four-incidence ladder.

## Three archive bridges
- [Rule 30 cross-fold pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): keep a named cross-port return even if internal bits alone leave a phase.
- [Atomic clustered witnesses](https://github.com/eliottcassidy2000/math/commit/090d537daf12d3eed7f0b282d818977e2f361eb8): count the actual cluster supports instead of collapsing total incidences.
- [Gilbreath full-cone midpoint lift](https://github.com/eliottcassidy2000/math/commit/d936ef8de55c3214aae85d41459f21c69ac88317): a single marked defect localizes the exceptional recursive step; the actual mark must survive the extension.

Nemenyi's [four-slack identity](https://github.com/eliottcassidy2000/math/blob/8175d5347bb1d8e192f3ec57d13666bf96fcbab5/research/nemenyi-erdos151-mixed-pentagon-two-per-cycle-deficit-exact-four-slack-identity.md) gives an immediate further improvement. Let b be the number of non-volume-tight clusters. Each has a>=2, so D>=2b, and each can support at most one two-private-site pentagon (two of its at most three exterior ports, with no reuse), so A<=b. The term D+I-4c is >=b by a>=2 and i>=3 there and Shannon's bound elsewhere. Also D-A>=b. Therefore 2delta>=4T+2b, or **N<=2S+3T-b**. This retains the non-tight component count explicitly.

After Gauss's independent exclusion of (0,4) and (1,3), [the third-deficit theorem](https://github.com/eliottcassidy2000/math/blob/f605ff4c2b98e587f390fecba3526389fdcb0756/research/erdos151-square-cluster-third-deficit-unit.md) gives D+I-4c>=c. The new A<=b and D>=2b therefore improve the combined bound to **N<=2S+3T-ceil((c+b)/2)**, with b non-volume-tight clusters. Also the local next-rung pair (1,4) is impossible regardless of the pentagon profile.
