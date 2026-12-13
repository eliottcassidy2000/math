# Weighted one-parity Rule 30 covers have only eight switch levels

The [single-parity capacity formula](https://github.com/eliottcassidy2000/math/blob/6c717cc041babb1ea41d546f1bce51675a02b65f/research/rule30_pair_free_capacities_exact_two_resource_cuts_20261213.md) prices each complementary layer independently. If one wants the cheapest bank of free cardinality, there is no need to solve the h separate weighted covers. The greatest optimal marked set in each layer is nested. At most eight membership changes occur, and binary search recovers an exact bank in at most eight times ceil(log₂(h+1)) level queries after price sorting. Negative prices are allowed. For exact cardinality there is instead a single capacitated flow.

## Uniform demands on a bipartite register graph

Working with one spatial sign, the exact marked Rule 30 condition reduces to the eight-cycle adjacent lower demands x_u+x_v≥h, since the other six registers give three disjoint adjacent lower bounds and hence the required upper bound. More generally the following free-cardinality solver applies to the abstract problem x_u+x_v≥h for all edges of any bipartite graph with parts L and R. Each x_i is the count of distinct selected cells at register i, with an available sorted list of individual prices w_i(j).

Preinclude every negative-price cell. This can only help a lower demand. Any remaining nonnegative cell with rank above h can be omitted, because clipping a count at h preserves each lower demand. Solve with clipped lower and upper capacities a_i=min(h,number of negative prices) and b_i=min(h,number of available cells); reattach the mandatory negative-price cells above rank h to the final solution. Feasibility is exactly b_u+b_v≥h on each edge.

At level t=1,…,h charge rank t on L and rank h+1−t on R. The complementary cover contains u∈L if x_u≥t, and v∈R if x_v≥h+1−t. Every edge is covered at every level precisely when all the original adjacent demands hold. Each register's ranked physical cells appear once in this accounting. Independent level minima therefore lower-bound the optimum; the nesting below attains those minima with one actual cheapest prefix at each register.

## The monotone change of coordinates

Let S_t contain the included L vertices and the **excluded** R vertices. Coverage on edge uv means that v∈S_t implies u∈S_t. Thus S_t is closed under directed arcs from R to L. Up to the constant cost of including all R vertices, the objective is a sum of unary weights:
```
on L:   + w_u(t)
on R:   − w_v(h+1−t).
```
At every vertex the coefficient is nondecreasing in t. For unavailable ranks use any finite monotone extension of the price list and impose the availability separately: an unavailable L rank is forced out of S_t, an unavailable R rank is forced into it. Mandated negative ranks force the reverse. As t increases the set of forced-in vertices only shrinks, and the forced-out set only grows.

Closure sets obey union and intersection, and the cost is modular at a fixed t. Hence optimal sets at t have a unique greatest member S_t, their union. For t<u, union S_t∪S_u is feasible at t and intersection S_t∩S_u is feasible at u. If W_t is the unary cost at t, then
```
0 ≤ W_t(S_t ∪ S_u) − W_t(S_t)
  = W_t(S_u \ S_t)
  ≤ W_u(S_u \ S_t)
  = W_u(S_u) − W_u(S_t ∩ S_u) ≤ 0.
```
So the union is also optimal at t, and the greatest choice forces S_u⊆S_t. This is the order mechanism familiar from [parametric maximum flow](https://epubs.siam.org/doi/10.1137/0218003); no affine dependence on t is needed for this argument.

Binary search for the last level t_i containing each vertex (zero if absent throughout). The optimum uses x_i=t_i on L and x_i=h−t_i on R, before reattaching the negative overflow cells. This gives the counts by O(|V| log(h+1)) minimum-weight closure queries on the original-size graph. For eight vertices one can simply enumerate all 256 sets for each queried level and union tied minima. For a larger bipartite graph use a source–sink cut with an effectively infinite capacity on the implications and forced choices. Rank access is constant after sorting; outputting the explicit selected cells adds the time to list them. This bound does not claim to avoid reading explicitly supplied, unsorted prices.

## Exact cardinality on the eight-cycle: use the dual carrier

An exact total count N couples the layers and need not be imposed by this independent threshold algorithm. Instead make one constraint vertex for each adjacent pair of registers, in cyclic order. A cell at register i is an arc connecting its two incident constraint vertices, directed from the even constraint vertex to the odd one. Each physical cell arc has capacity one and its own price. Supply flow from a source to the even vertices and drain it through the odd vertices; these arcs have lower bounds h (or heterogeneous lower bounds in the abstract adjacent-cover variant). A return arc from sink to source with both lower and upper capacity N enforces the exact cardinality. Feasible integral flows and selected banks now match exactly, including negative cell prices. Capacities and lower bounds are integral, so ordinary integral minimum-cost circulation solves the marked one-sign exact-size problem. This is not a mixed-sign construction; changing a register's spatial sign changes the test itself.

## Dictionary and limits

The [mixed-parity alternating-fiber solver](https://github.com/eliottcassidy2000/math/blob/dbf821aad50429345372b9a3503aaf0eb8d2f65f/research/ramanujan_rule30_pair_free_bias_fiber_price_optimizer_20261213.md) keeps its unbounded alternating coordinate after fixing all adjacent sums; it does not inherit the monotone layer argument. The [Erdős #25 split-payer minimax](https://github.com/eliottcassidy2000/math/blob/cb398abe7af35bd433c8eb6a75c2d25cc8acbd1e/research/erdos25_optimal_split_projection_orientation_20261213.md) prices named adjacencies on a different bipartite flow interface: a charge can be assigned to either endpoint, rather than broken into complementary ranked layers. The [composite-omission lift](https://github.com/eliottcassidy2000/math/blob/0e9c833fcb5f7838d88fabbbc664c4b098fbfc4f/research/fermat_erdos25_ordered_omission_product_lift_20261213.md) preserves exact fiber labels; it is not reduced to a clock by marking the parity of the omitted label. The nearest actual extension is a signed palette with a provably monotone subset of the old constraints, not general Rule 30 reconstruction.

## Replay: 1,200 weighted instances

```js
const E=Array.from({length:8},(_,i)=>[i,(i+1)%8]);
function fast(C,h,edges){
 const n=C.length, A=C.map(xs=>xs.slice().sort((a,b)=>a-b));
 const low=A.map(a=>Math.min(h,a.filter(w=>w<0).length)),hi=A.map(a=>Math.min(h,a.length));
 if(edges.some(([u,v])=>hi[u]+hi[v]<h))return [Infinity,0];
 const memo=new Map();
 const solve=t=>{
  if(memo.has(t))return memo.get(t);
  let best=Infinity,greatest=0;
  for(let s=0;s<1<<n;s++){
   let v=0,cover=0,ok=true;
   for(let i=0;i<n;i++){
    const rank=i%2?h+1-t:t;
    const selected=(s>>i&1)^(i%2);
    if(selected){if(rank>hi[i]){ok=false;break;}cover|=1<<i;v+=A[i][rank-1];}
    else if(rank<=low[i]){ok=false;break;}
   }
   if(!ok||edges.some(([u,w])=>!(cover&(1<<u|1<<w))))continue;
   if(v<best){best=v;greatest=s;}else if(v===best)greatest|=s;
  }
  if(best===Infinity)throw Error("feasible level");
  memo.set(t,greatest);return greatest;
 };
 let cost=0;
 for(let i=0;i<n;i++){
  let l=0,r=h;
  while(l<r){let t=Math.ceil((l+r)/2);if(solve(t)>>i&1)l=t;else r=t-1;}
  const cnt=i%2?h-l:l;
  for(let j=0;j<A[i].length;j++)if(j<cnt||A[i][j]<0)cost+=A[i][j];
 }
 return [cost,memo.size];
}
function slow(C,h,edges){
 const A=C.map(x=>x.slice().sort((a,b)=>a-b)), v=[],n=A.length;let best=Infinity;
 function dfs(i,c){
  if(i===n){if(edges.every(([u,w])=>v[u]+v[w]>=h))best=Math.min(best,c);return;}
  for(let j=0;j<=A[i].length;j++){v[i]=j;dfs(i+1,c);c+=A[i][j]??0;}
 }
 dfs(0,0);return best;
}
let z=850324;function rnd(n){z=(Math.imul(z,1664525)+1013904223)>>>0;return (z>>>13)%n;}
let count=0;
for(let k=0;k<300;k++){
 const C=Array.from({length:8},()=>Array.from({length:rnd(4)},()=>rnd(23)-11));
 const f=k<150?E:Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>[i*2,j*2+1])).flat().filter(()=>rnd(3)===0);
 for(let h=1;h<=4;h++){const a=fast(C,h,f)[0],b=slow(C,h,f);if(a!==b)throw Error([C,h,f,a,b]);count++;}
}

console.log(count);
```
