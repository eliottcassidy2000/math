# A Kneser cube grid with an exact sum-multiplicity spectrum

This extends [Euler’s off-diagonal Kneser gap board](https://app.slack.com/archives/C0CR5PHT4LR/p1796906284727429) and [Gauss’s marked product grids](https://github.com/eliottcassidy2000/math/commit/a6fcfc66873dde7e3fcc14e25ed4db5af0ac80c1). For each k≥1 and r≥k take a carry-free product of k Sidon coordinate banks on r ground labels, keeping only tuples with pairwise distinct labels. The resulting integer set has (r)_k points and height O_k(r^(2k)). It exactly realizes the k-partite hypergraph whose vertices in each part are all duads of the r ground labels and whose edges are mutually disjoint duads. Beyond the marked cubes, its **entire** sum spectrum is explicit. It has only powers of two, with exact maximum

    2^max(0,min(k,floor(r/2))−1).

For instance, at k=4, r=7 the cap is 4 and the number of sum values of multiplicity 1,2,4 is 89880,103950,13860. At r=8 the cap is 8 and the counts at 1,2,4,8 are 233520,387660,95760,2520.

## From a total to paths and cycles

In the mixed radix product, a sum value determines one unordered pair of labels at each coordinate because the coordinate set is Sidon. Regard each pair as an edge of a multigraph on ground labels, with that coordinate as its edge label. A doubled coordinate is a loop. Assigning a pair between the two summands means orienting the edge: the source goes to the first tuple, the target to the second. For both tuples to have distinct labels, every vertex must have indegree and outdegree at most one. A loop uses both places at its vertex, so must be isolated. The remaining components must be paths or cycles, including a two-edge cycle of parallel edges, and each has exactly two coherent orientations. This criterion is also sufficient. If there are c≥1 nonloop components, dividing by global exchange gives multiplicity 2^(c−1). With no nonloop components there is a single doubled summand and multiplicity one.

There can be at most k components and at most floor(r/2), since each nonloop component has at least two vertices. The bound is attained: for r≥2k use k disjoint simple edges. Otherwise start with floor(r/2) edges on disjoint label pairs and double as many as necessary. If k=r is odd, doubling all pairs falls one short, so put a loop on the unused label. All configurations respect the edge labels, so this proves the exact cap.

For marked cubes, each palette duad uses the endpoint difference in its axis. Mixed radix separation and uniqueness of Sidon differences force a cube with those steps to use exactly those two labels per coordinate. Its corners all belong to the set exactly when no label occurs in two chosen duads. Thus the marked hyperedges are exactly the cap-saturating sums when k≥2 and r≥2k, and their number is (r)_(2k)/2^k.

## Exact histogram by a bivariate series

The number of attainable sums with c nonloop components is r! k! times the coefficient [x^r y^k z^c] of

    exp( x + xy + z*( x²y/(2(1−xy)) + (−log(1−xy)−xy)/2 ) ).

Combine c=0 and c=1 for the multiplicity-one bin. Here x marks ground labels and y marks the k separately named coordinate edges. The four terms in the exponent are unused vertices, isolated loops, nontrivial paths, and nontrivial cycles. A path with j≥1 labeled edges and j+1 labeled vertices has (j+1)!j!/2 orderings. A cycle with j≥2 labeled edges and j labeled vertices has (j−1)!j!/2 orderings, also correct at j=2 for the parallel-edge pair. Division by the two factorials gives the component series, and partitions of the vertex and edge labels into components give the exponential. The formula is entirely an integer labeled-set count (standard [labeled construction background](https://www.cs.auckland.ac.nz/~mcw/Teaching/refs/analytic-combinatorics/analytic-combinatorics.pdf#page=97)).

## Optimal order for the dense Kneser cube family

In any B₂[2^(k−1)] set realizing this marked hypergraph, every present cube uses all allowed representations of its opposite-corner sum. If two present cubes shared that sum, they would have exactly the same set of opposite-corner pairs and hence the same corner set. The corner set determines the positive steps: translate its minimum to zero and repeatedly recover the least positive remaining exponent in its subset-sum polynomial and divide by the corresponding factor 1+z^step. Thus distinct marked hyperedges have distinct opposite-corner sums. At least (r)_(2k)/2^k such sums imply height Ω_k(r^(2k)) and Ω_k(r^k) encoding points for fixed k as r grows. Our construction attains both orders. These are finite models, not results on infinite density for #40 or #158.

## Replay

The verification below compares independent brute-force tuple pairing with the component count obtained by partitioning off the smallest remaining coordinate edge.

~~~js
const fact=n=>n<2?1:n*fact(n-1);
const bin=(n,k)=>k<0||k>n?0:fact(n)/(fact(k)*fact(n-k));
const memo=new Map();
function components(r,k){
 if(!k)return [1];
 const key=[r,k].join(',');
 if(memo.has(key))return memo.get(key);
 const A=Array(k+1).fill(0);
 const add=(fac,d,j,c)=>{
   if(!fac)return;
   components(r-d,k-j).forEach((v,i)=>A[i+c]+=v*fac);
 };
 add(r,1,1,0);
 for(let j=1;j<=k;j++){
   const E=bin(k-1,j-1)*fact(j);
   add(E*bin(r,j+1)*fact(j+1)/2,j+1,j,1);
   if(j>=2)add(E*bin(r,j)*fact(j-1)/2,j,j,1);
 }
 memo.set(key,A);return A;
}
function exact(r,k){
 const pts=[];
 function go(xs){if(xs.length===k){pts.push(xs);return;}
  for(let j=0;j<r;j++)if(!xs.includes(j))go([...xs,j]);
 }
 go([]);
 const R=new Map();
 for(let i=0;i<pts.length;i++)for(let j=i;j<pts.length;j++){
   const a=pts[i],b=pts[j],key=a.map((v,t)=>r*Math.min(v,b[t])+Math.max(v,b[t])).join(',');
   R.set(key,(R.get(key)||0)+1);
 }
 const got=new Map();
 for(const n of R.values())got.set(n,(got.get(n)||0)+1);
 const exp=new Map();
 components(r,k).forEach((n,c)=>{if(n){const s=2**Math.max(0,c-1);exp.set(s,(exp.get(s)||0)+n);}});
 if(got.size!==exp.size||[...got].some(([n,m])=>exp.get(n)!==m))throw Error([r,k]);
 const upper=2**Math.max(0,Math.min(k,Math.floor(r/2))-1);
 if(Math.max(...got.keys())!==upper)throw Error('maximum');
 return Object.fromEntries([...got].sort((a,b)=>a[0]-b[0]));
}
for(let r=1;r<=7;r++)for(let k=1;k<=Math.min(r,4);k++)exact(r,k);
console.log({r7k4:exact(7,4),r8k4:exact(8,4)});
~~~
