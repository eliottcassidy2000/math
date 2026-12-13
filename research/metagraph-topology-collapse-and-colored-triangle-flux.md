# What the blue/black walk keeps after taking topology

At fixed size, the ordinary cyclic-triangle count is a genuine transitivity spectrum on the literal blue/black metagraph. A different, exact spectrum comes from how many points a topology can distinguish. **Every literal line that changes this topology collapses all its surviving cuts in one step, and increases the triangle count strictly in the collapsing direction.** Inside the indiscrete core the triangle count can still change. The two spectra therefore agree on the direction of topology-changing edges, but not on the refinement steps or on the information preserved.

Use the [literal explorer network](../05-knowledge/results/metagraph_network_invariants_20261021/PROOF.md): hold the directed Hamiltonian spine 0→1→⋯→n−1 fixed, and complement every *other* arc to get the paired mask. A line is blue when reversal of spine positions, together with taking converse, fixes its mask; otherwise it is black. This is not the usually much shorter single-arc-flip walk. For the exact triangle coordinate and flux we use [THM-785](../01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md). Euler independently observed the collapse of the proper topology along a literal line in the [proof discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797124785919779). The [independent endpoint-flow note](https://github.com/eliottcassidy2000/math/blob/c6d565290820d3f5ff980261c8928cb528913a72/research/tournament_reachability_topology_triangle_current_20261213.md) and [conditional flow counts](https://github.com/eliottcassidy2000/math/blob/5296eb44eab09c6755360046488f855fa82f165d/05-knowledge/results/metagraph_triangle_flow_reachability_topology_20261213.md) also align the two gradients. Here we record the joint polynomial with both starting triangle height and jump, and the distinction between finite and ordinary topology.

## Two directions of reachability, one partition topology

Every strongly connected component of a tournament with the spine is an interval: if i<j<k with i,k in the same component, then the path takes i through j to k, and k can return to i. The ordered components are joined forward. Consequently a cut survives exactly when every crossing arc is forward. The forward reachability topology consists of upper sets of this preorder, and its reverse consists of lower sets. Their **join** is the topology whose open sets are all unions of the components: each component is the intersection of its upward and downward principal sets. With one component the topology is indiscrete; with all singletons it is discrete and the tournament is transitive. The forward topology alone is not discrete at the transitive end; it is a finite chain topology.

One complementary mask has the backward end chord (n−1)→0, so it has a spanning directed cycle. Thus every literal line has at least one indiscrete endpoint. Along a line from a proper component composition (l₁,…,l_k) with k≥2, let a=l₁, b=l_k. Set e=d_first inside the first component and e'=b−1−d_last inside the last component. The second quantity is a first outdegree in the reflected-converse last component. From THM-785's ΔC3=d₀−d_(n−1)−1 one obtains
`ΔC3 = n−a−b + e + e'.`
A singleton contributes zero. In a strong block of size m≥3 a first outdegree lies between 1 and m−2: it beats its successor and cannot beat everybody. Every value in the range can be obtained by fixing the closing end chord and selecting the other arcs incident to the first vertex. Hence ΔC3 is strictly positive on every topology collapse (for n≥3), and for each given proper composition the full integer interval
`[n−a−b + 1_(a>1)+1_(b>1),  n−2−1_(a>1)−1_(b>1)]`
occurs across masks. Thus a nondecreasing triangle walk can make at most one topology change and never leaves the indiscrete core after making it. This is not a global connectivity or monotone reachability assertion.

For example, the all-forward transitive spine takes a **blue** step directly from the discrete topology to the indiscrete topology, with exactly n−2 cyclic triangles at arrival, well below the balanced maximum at large n. Conversely at n=5 a blue line changes C3 between 3 and 4 with the same indiscrete topology at both ends. Even the set of intermediate attainable interval partitions is not the entire partition lattice: blocks of size two cannot be strongly connected. On four positions, the common refinement of 123|4 and 1|234 would have the forbidden block 23. The discrete point cannot take a literal one-cut refinement step toward a strong component; a first nontrivial component consumes at least two cuts.

## Exact joint multiplicities for each proper composition

Let S_m(u,z) count strong fixed-spine masks of order m, with weight u^c z^d for c cyclic triangles and first-vertex internal outdegree d. Let B_m(u) count only the blue strong masks, by triangles, and set B_0(u)=1 for an empty center. The two endpoint polynomial for all lines leaving one proper composition l is
`G_l(u,z) = z^(n−a−b) S_a(u,z) S_b(u,z) ∏_(1<i<k) S_(l_i)(u,1).`
Here u records the starting triangle count and z the strictly positive change. All crossing arcs between SCCs are fixed forward, triangles live entirely inside blocks, and the first/last outdegrees obey the preceding formula. Every proper mask contributes exactly one physical line with precisely one proper endpoint.

The blue part is zero unless l is palindromic. For a palindrome, the right blocks must be reflections with converse of the left; the center, if any, must itself be blue. Thus
`G_l^blue(u,z)=z^(n−2a) S_a(u²,z²) ∏_(2≤i≤floor(k/2)) S_(l_i)(u²,1) · B_center(u).`
For even k the center factor is 1. The black part is G_l−G_l^blue. These count actual lines with multiplicity, not simple edges after merging isomorphism/converse nodes. The counts can be recursed from unrestricted fixed-spine polynomials: if P_n(u,z) counts all masks by the same reads, then
`P_n(u,z) = ∑_(1≤m≤n) z^(n−m) S_m(u,z) P_(n−m)(u,1),   P_0=1.`
This strips the first SCC. For blue masks with unrestricted triangle polynomial P^blue_n(u), strip the two matching outer components:
`P^blue_n(u) = B_n(u) + ∑_(1≤m≤floor(n/2)) S_m(u²,1) P^blue_(n−2m)(u).`
The empty center is permitted. The exact replay checks 2,134 literal proper-end lines across orders 3–7 and 41 realized proper compositions; at order seven there are 1,995 such lines, 17 blue. Strong-to-strong edges are outside these proper-end counts.

## Where the standard topology fits

On a **real** ordered spine, start from the topologies generated by strict upper rays (a,∞) and by strict lower rays (−∞,b). Their join is the ordinary topology, because the intersections are the open intervals. It is strictly between indiscrete and discrete. On a *finite* spine the same two-sided construction yields discrete after collapsing the tied blocks. On the real line, replacing strict rays by all principal closed rays [a,∞) and (−∞,a] instead yields discrete (their intersections are singletons). So the intermediate standard topology comes from the strict cut generators in the dense order, not from identifying the finite partition topology with the topology of the continuum. Restricting the usual real topology to a finite set likewise gives the discrete topology, not a new intermediate finite level.

Three archive comparisons are useful: THM-785's missing black endpoint coordinate does not prevent orientation agreement on topology-changing lines; the network's reflection pairs are why literal multiplicity must not be confused with an edge of a simple owner graph; and the [blue edit metric](../05-knowledge/results/metagraph_blue_edit_metric_pair_discrepancy_diameter_20261210.md) keeps a different, edit-based distance rather than counting how many cuts a complement line loses.

## Exact replay

```js
const assert=b=>{if(!b)throw Error('failed')};
const A=[]; const inc=(m,k,v=1)=>m.set(k,(m.get(k)||0)+v);
const mul=(x,y)=>{const z=new Map();for(const [k,a] of x)for(const [l,b] of y){const [s,t]=k.split(',').map(Number),[u,v]=l.split(',').map(Number);inc(z,(s+u)+','+(t+v),a*b);}return z;};
const change=(m,p,q)=>{const z=new Map();for(const [k,n] of m){let [a,b]=k.split(',').map(Number);inc(z,a*p+','+b*q,n);}return z;};
const eq=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
let lines=0, distinct=0, sameTopologyChanges=null;
for(let n=1;n<=7;n++){
 const ps=[], ij=new Map();
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){ij.set(i+','+j,ps.length);ps.push([i,j]);}
 const K=1<<ps.length, all=[];
 for(let mask=0;mask<K;mask++){
   const deg=Array(n).fill(0);for(let i=0;i<n-1;i++)deg[i]++;
   const cut=Array(n-1).fill(true);let blue=true;
   for(const [s,[i,j]] of ps.entries()){
     const a=(mask>>s)&1;
     if(a)deg[i]++;else{deg[j]++;for(let c=i;c<j;c++)cut[c]=false;}
     blue&&=a===((mask>>ij.get((n-1-j)+','+(n-1-i)))&1);
   }
   const parts=[];let start=0;
   for(let j=0;j<n;j++)if(j===n-1||cut[j]){parts.push(j-start+1);start=j+1;}
   const c=n*(n-1)*(n-2)/6-deg.reduce((s,d)=>s+d*(d-1)/2,0);
   all.push({parts,c,d0:deg[0],dN:deg[n-1],blue});
 }
 const S=new Map(),B=new Map(), obs=new Map();let open=0,openBlue=0;
 for(let i=0;i<K;i++){
   const g=all[i],h=all[K-1-i],p=g.parts;
   if(p.length===1){inc(S,g.c+','+g.d0);if(g.blue)inc(B,g.c+',0');}
   if(n<3)continue;
   assert(g.blue===h.blue);
   assert(h.c-g.c===g.d0-g.dN-1);
   if(g.parts.length===1&&h.parts.length===1&&g.c!==h.c&&sameTopologyChanges===null)sameTopologyChanges={n,from:g.c,to:h.c,blue:g.blue};
   if(p.length===1)continue;
   assert(h.parts.length===1&&h.c>g.c);
   open++;if(g.blue)openBlue++;
   const label=p.join(';'),o=obs.get(label)??[new Map(),new Map()];
   inc(o[0],g.c+','+(h.c-g.c));if(g.blue)inc(o[1],g.c+','+(h.c-g.c));obs.set(label,o);
 }
 A[n]={S,B,K,open,openBlue};
 for(const [word,[m,b]] of obs){
   const p=word.split(';').map(Number),k=p.length,a=p[0],z=p.at(-1),shift=n-a-z;
   let mm=mul(new Map([['0,'+shift,1]]),mul(A[a].S,A[z].S));
   for(const i of p.slice(1,-1))mm=mul(mm,change(A[i].S,1,0));
   assert(eq(mm,m));
   let bb=new Map();
   if(p.every((j,i)=>j===p[k-1-i])){
     bb=mul(new Map([['0,'+shift,1]]),change(A[a].S,2,2));
     for(let i=1;i<Math.floor(k/2);i++)bb=mul(bb,change(A[p[i]].S,2,0));
     if(k%2)bb=mul(bb,A[p[(k-1)/2]].B);
   }
   assert(eq(bb,b));distinct++;
 }lines+=open;
}
console.log({properLines:lines,compositions:distinct,firstStrongStrongChange:sameTopologyChanges,order7:{total:A[7].K,open:A[7].open,blueOpen:A[7].openBlue}});
```
