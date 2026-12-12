# A small cyclic core makes the common Smith order fixed-parameter tractable

For the [two-prime depth-one Smith height](littlewood_two_prime_smith_height_forest_split_algorithm_20261212.md), represent target residue pairs as edges of a simple bipartite graph G. The cost of an order is obtained from the total price of residue runs. Equivalently partition the incident edges of each vertex into split copies, all with its original price, so that the split graph is a caterpillar forest. [Common ordering is NP-complete even at two depth-one primes](https://github.com/eliottcassidy2000/math/commit/1a2fae7f), while the forest algorithm has no degree bound.

**With feedback edge number k=|E|−|V|+number of components, the exact weighted optimum and a realizing order are computable in 2^O(k log(k+1)) times polynomial work.** In particular unicyclic incidence graphs of arbitrary size admit an exact polynomial algorithm. The state must check for cycles *after* splitting: breaking all original simple cycles separately is not sufficient.

## Split vertices with prescribed core ports

Call a split copy a leaf if it has exactly one incident edge. The local condition for a caterpillar forest is that each nonleaf copy has at most two nonleaf neighbors, in addition to global acyclicity.

Peel off the trees outside the 2-core. Compute their [two-flag dynamic-programming tables](littlewood_two_prime_smith_height_forest_split_algorithm_20261212.md) as before. At a core vertex v, the incident core halfedges are distinguished slots. Prescribe their partition into split copies, the leaf/nonleaf flag of each copy, and the flag at the far end of each distinguished edge. A prescribed leaf copy must contain exactly one slot and receive no more edges. A prescribed nonleaf copy is reserved; let it initially contain s_i slots and I_i heavy slots (ones whose far ends are nonleaves). If I_i>2 it is impossible.

Aggregate ordinary child edges by the old two tallies L,I of light and heavy edges assigned to nonleaf copies. All other ordinary edges are singleton copies. With no reserved nonleaf copy, the old grouping formula applies. Otherwise, enumerate h_i∈{0,…,2−I_i} heavy ordinary edges placed into each reserved copy and require Σh_i≤I. A reserved copy with s_i+h_i=1 consumes one light ordinary edge. Write D for the number of these deficits, and I′=I−Σh_i. The cheapest new nonleaf groups then number g=ceil(I′/2), with zero when I′=0. This is possible precisely when L≥D+2g−I′: pair the remaining heavy edges, provide one light edge if their number is odd, and put any extra light edges into a reserved copy. All copies then have their requested flags and obey the heavy-neighbor cap. This combines the old O(deg(v)^3) tally work with only O(3^h) extra assignments when h core slots are distinguished. Predecessors reconstruct the actual partition, not just its cost.

## Compress the remaining cycle test to O(k) ports

For one connected component with k≥2, its 2-core has at most 2k−2 vertices of degree at least three, and at most 3k−3 chains between them after suppressing the degree-two internal vertices. This is the standard [feedback-edge core bound](https://www.uni-marburg.de/de/fb12/arbeitsgruppen/algorith/paper/hyper-algorithmica-c.pdf/%40%40download/file/hyper-algorithmica-c.pdf); it also follows from Σ(deg−2)=2k−2. Chains may return to the same vertex or run parallel. For a pure cycle choose one arbitrary core vertex as a distinguished terminal, giving one chain back to itself. Tree components are solved separately.

For each chain, compute its minimum internal cost for each choice of the two endpoint flags at **both ends** (the branch-side flag and the adjacent flag), and for one additional boolean: whether the chain survives intact. Along the chain this is a constant-state linear walk combining the local two-slot tables: consecutive edge flags must agree, and the survival boolean is the conjunction of joining the two slots at every interior vertex. For a chain with no internal vertex, simply require the endpoint flags to describe the same edge. Attached tree subcosts belong to their own core vertex's table, so no cost is counted twice.

Enumerate the endpoint flags, the partition of slots at branch vertices, and the survival bits for the O(k) chains. These are 2^O(k log(k+1)) configurations. In each, make one compressed vertex for each branch copy with at least one core slot and insert an edge for each surviving chain between its two copies. Reject cycles, including loops and parallel-edge two-cycles. The test is exact: attached forest edges cannot enter any cycle, and a broken chain has only terminal or isolated pieces, never another connection between branch copies. An intact chain supplies exactly its recorded edge. Every surviving complete split therefore satisfies both the local nonleaf condition and global acyclicity, and gives an order by reading the resulting caterpillars along their spines.

As a warning, consider two squares meeting at v. Split v into two copies, and put one edge from each square in each copy, crosswise. Neither original square survives as a simple cycle after splitting, but the two broken squares now concatenate into one cycle. The compressed test sees parallel edges between the two new copies, so it rejects this choice. A rule that checks each original simple cycle separately would accept it.

## Exact component checks

The replay compares the local group formula to complete partition enumeration in 5,355 small prescribed-slot cases. It also checks cycle detection before and after suppressing chains in 4,000 split configurations of a loop, theta, figure-eight, or linked-square core. The algorithm uses arbitrary positive vertex prices, so it applies to log p and log q without requiring equal costs.

```js
function partitions(n,f){
 const a=Array(n).fill(0);
 function go(i,last){if(i===n){f(a,last+1);return;}
  for(let v=0;v<=last+1;v++){a[i]=v;go(i+1,Math.max(last,v));}
 }
 if(n)go(1,0);else f([],0);
}
function formula(G,flag,heavy,L,I){
 const sizes=[],counts=[],bits=[];
 for(let i=0;i<G.length;i++){
   const g=G[i];sizes[g]=(sizes[g]??0)+1;counts[g]=(counts[g]??0)+heavy[i];
   if(bits[g]!==undefined&&bits[g]!==flag[i])return Infinity;bits[g]=flag[i];
 }
 const reserved=[];
 for(let i=0;i<sizes.length;i++){
  if(bits[i]===0){if(sizes[i]!==1)return Infinity;}
  else {if(counts[i]>2)return Infinity;reserved.push([sizes[i],2-counts[i]]);}
 }
 if(!reserved.length){
  const g=L+I?Math.max(1,Math.ceil(I/2)):0;
  return 2*g<=L+I?sizes.length+g:Infinity;
 }
 let min=Infinity;
 function assign(k,H,D){
  if(k===reserved.length){
   const g=Math.ceil((I-H)/2);
   if(D+2*g-(I-H)<=L)min=Math.min(min,sizes.length+g);return;
  }
  const [s,c]=reserved[k];for(let h=0;h<=c&&H+h<=I;h++)assign(k+1,H+h,D+(s+h<2));
 }
 assign(0,0,0);return min;
}
let tests=0;
for(let d=0;d<=3;d++)for(let L=0;L<=4;L++)for(let I=0;L+I<=4;I++)
for(let m=0;m<(1<<d);m++){
 const heavy=Array.from({length:d},(_,i)=>m>>i&1);
 const full=[...heavy,...Array(L).fill(0),...Array(I).fill(1)],best=new Map();
 partitions(full.length,(a,k)=>{
  const size=Array(k).fill(0), used=Array(k).fill(0);a.forEach((x,i)=>{size[x]++;used[x]+=full[i];});
  if(a.slice(d).some(x=>size[x]<2)||size.some((x,i)=>x>1&&used[i]>2))return;
  const flag=a.slice(0,d).map(x=>+(size[x]>1)),key=a.slice(0,d).join("")+":"+flag.join("");
  best.set(key,Math.min(best.get(key)??Infinity,k));
 });
 partitions(d,G=>{for(let b=0;b<(1<<d);b++){
  const flag=Array.from({length:d},(_,i)=>b>>i&1);
  const key=G.join("")+":"+flag.join("");
  if(formula(G,flag,heavy,L,I)!==(best.get(key)??Infinity))throw Error("local groups");
  tests++;
 }});
}
function cyclic(E){
 const p=new Map();
 function root(x){if(!p.has(x))p.set(x,x);return p.get(x)===x?x:root(p.get(x));}
 for(const [a,b] of E){const x=root(a),y=root(b);if(x===y)return true;p.set(x,y);}return false;
}
let seed=20261212,skeleton=0;
const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>28)%3;};
for(const paths of [[[0,1,2,3,0],[0,4,5,6,0]],[[0,2,1],[0,3,1],[0,4,1]],
 [[0,1,2,3,0],[4,5,6,7,4],[0,8,4]],[[0,1,2,3,0]]]){
 for(let t=0;t<1000;t++){
  const E=[],F=[];
  for(const P of paths){
   let prev=null,start=null,end=null,live=true;
   for(let j=1;j<P.length;j++){
    const a=P[j-1]+":"+rnd(),b=P[j]+":"+rnd();E.push([a,b]);
    if(prev!==null&&prev!==a)live=false;if(start===null)start=a;
    end=b;prev=b;
   }
   if(live)F.push([start,end]);
  }
  if(cyclic(E)!==cyclic(F))throw Error("cycle contraction");skeleton++;
 }
}
console.log({localGroupingChecks:tests,skeletonChecks:skeleton});
```
