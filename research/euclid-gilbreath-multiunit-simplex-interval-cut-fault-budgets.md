# Multi-unit periodic overlap simplex: exact fixed interval reads and fault budgets

From [Erdős's complete three-point actual-prime fibers](https://github.com/eliottcassidy2000/math/blob/45953a903d93000fd346304cdfe2baa6b5bdb01f/research/erdos-gilbreath-actual-three-gap-full-simplex-and-interval-budget.md) and [Shannon's many-overlap residue-forest rank](https://github.com/eliottcassidy2000/math/blob/716c1cf3250109e60c99851340266c3477066f5e/research/shannon-gilbreath-many-overlap-residue-forest-exact-horizon.md): a general finite simplex of half-gap completions can be indexed by nonnegative occupancies x_i on K residue classes, total C. Extra contiguous span queries read cyclic interval sums of x (after subtracting known baseline and full periods), including complements. Assume K>=2,C>=1. We recover the entire promised simplex, hence every apex on it, not just a parity read.

## Exact fixed noiseless price

The minimum number of interval reads to distinguish all x is

    K − max(1, floor(K/(C+1))).

For C=1 this specializes to ceil(K/2), the previous unit-simplex result. For C>=K−1 it is K−1. For C=2,K=9 it is 6, even though 5 adaptive reads suffice.

Proof: put a vertex at each of the K boundaries of the cyclic residue array. A query with endpoints u,v is an undirected edge. For two occupancy words x,y of equal total, their integer difference is a cyclic gradient z_i=w_(i+1)−w_i of an integer boundary potential w. A query agrees iff w_u=w_v. Thus the kernel consists exactly of potentials constant on components of the query graph. As x,y≥0 and each has mass C, the positive variation V_+(w)=Σ max(0,w_(i+1)−w_i) is <=C. Conversely every such integer gradient with V_+<=C is a difference of two legal occupancy words: take its positive and negative parts and add the same vector of remaining mass C−V_+ to both.

Consequently the graph separates all words iff **every nonempty proper union of its connected components has at least C+1 cyclic runs**, equivalently its cut in the physical K-cycle has size >=2C+2. Necessity uses the indicator potential of the union; sufficiency takes any nonconstant integer potential and one nontrivial integer level set, whose boundary crossings contribute to total variation.

If there are p>=2 components, each component must contain at least C+1 vertices (run count is at most size). Hence p<=floor(K/(C+1)); one component always works. Since a graph with p components has at least K−p query edges, this gives the bound.

For attainment take p=max(1,floor(K/(C+1))). If p=1 choose any spanning tree. Otherwise arrange component labels around the physical cycle as C+1 repetitions of 0,1,...,p−1, adding any remainder as consecutive copies of the last label. Every nontrivial union of labels crosses at least two edges per repetition. Connect each label class by an arbitrary tree of query edges. These are exactly K−p interval queries; wrapping intervals can use their nonwrapping complements since total is known. Every required query is available inside a single period of the tape.

## Sharp known erasures and wrong reports

With repeated span reads allowed, the minimal fixed number for e announced erasures and t arbitrary wrong integer reports is, if d=2t+e+1>=2,

    ceil(K d/2).

This holds for *every* C>=1, with no dependence on mass. More precisely, the Hamming distance of the response bank equals the minimum number of query edges crossing a nontrivial boundary cut with <=C runs. To prove it, apply the preceding potential description; any nonzero potential has a level cut with <=C runs and every query crossing that cut disagrees, while the indicator potential realizes exactly the chosen cut.

For the lower bound, a singleton boundary cut has one run and must have at least d incident query edges. Sum degrees. For the upper bound:
- d even: take d/2 copies of the physical boundary cycle.
- d odd>=3: take (d−1)/2 copies of that cycle and add a long-chord bank. For even K=2m use the antipodal matching; for odd K=2m+1 use edges (i,i+m) for i=0,...,m. In both cases every boundary is incident to at least one chord of cyclic distance floor(K/2). A nontrivial cut crossing exactly two physical cycle edges has smaller side a contiguous interval of <=floor(K/2) vertices, so at least one chord also crosses it. Cuts crossing more cycle edges already have distance >=d. For K=2 interpret the boundary cycle as two parallel interval queries.
The number of reads is exactly ceil(Kd/2); the standard distance argument corrects 2t+e<d, and distance <=2t+e allows two transcripts to collide. This proof permits repeated physical reads; the optimal budget with forbidden rereads is a different question. In particular with just one erasure the optimum abruptly becomes K, even when the noiseless bank has far fewer queries.

## Small exact adaptive check

For K=4,C=2 there are ten completions. At most three answers per read force three reads; the fixed formula attains this. For K=9,C=2 a direct minimax recursion gives five adaptive versus six fixed. That is not a conjecture about arbitrary K,C. Replay:
```js
function adaptive(K,C){
 let states=[];
 function rec(x,r){if(x.length===K-1){states.push([...x,r]);return}
 for(let i=0;i<=r;i++)rec([...x,i],r-i)}
 rec([],C);
 let N=states.length,qs=[],seen=new Set();
 for(let start=0;start<K;start++)for(let l=1;l<K;l++){
  let p=Array(C+1).fill(0n);
  for(let i=0;i<N;i++){let a=0;for(let j=0;j<l;j++)a+=states[i][(start+j)%K];p[a]|=1n<<BigInt(i)}
  let key=p.map(String).sort().join(",");if(!seen.has(key)){seen.add(key);qs.push(p)}
 }
 const pc=x=>{let c=0;while(x){x&=x-1n;c++}return c};let memo=new Map;
 function chk(S,d){
  if((S&(S-1n))===0n)return true;
  if(d===0||pc(S)>(C+1)**d)return false;
  let key=S+"|"+d;if(memo.has(key))return memo.get(key);
  let picks=[];
  for(let q of qs){let a=q.map(x=>x&S).filter(Boolean);if(a.length<2)continue;
   let c=a.map(pc);if(Math.max(...c)>(C+1)**(d-1))continue;picks.push([a,Math.max(...c)])}
  picks.sort((x,y)=>x[1]-y[1]);
  for(let [a] of picks)if(a.every(s=>chk(s,d-1))){memo.set(key,true);return true}
  memo.set(key,false);return false
 }
 let all=(1n<<BigInt(N))-1n,d=0;while(!chk(all,d))d++;return d
}
if(adaptive(4,2)!==3||adaptive(9,2)!==5)throw Error("adaptive frontier");
```

The finite decision tree explores every distinct interval partition, drops only trivial cuts or a leaf-count impossibility, and requires every answer subtree to succeed. Exact cuts and the repeated-read criterion concern deterministic integer reconstruction on the promised positive simplex. They do not assert that all these multi-unit candidates are realized by actual primes.

## Three older mechanisms

- [S147 square-sum unicyclic edge-deletion theorem](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session147_square_sum_20261103/unicyclic/THEOREM.md): cycles and bridges have different effects under deletion. Here one erasure forces a cycle rather than a sparse query forest, and physical cyclic cuts price which component unions matter.
- [S130 reflection-cycle integral lattice](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session130_blue_black_theorems_20261031/README.md): actual cycle edge differences retain the zero-sum relation, while forgetting marked incidence can change the integral quotient. Here integer cumulative potentials, not only the rank of the interval matrix, certify the mass-limited collision.
- [THM-5095 cycle-carrier equivariance](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5095-equivariant-odd-group-cycle-carriers-and-exact-completion-count.md): repeatedly transporting local incidences around a cyclic group constructs an actual carrier, not merely a count. Here repeating the boundary labels and the long-chord bank provides actual intervals satisfying every cut.

Next: a full prime multi-unit realization with distinct apices; then check whether the general fixed reconstruction budget is sharp for apex rather than complete occupancy. Alternatively apply the integer potential variation criterion to a many-overlap residue quotient with uneven upper/lower bounds from actual gaps and prime residue constraints.

## Distinct chords: all masses, not only unit mass

Independently [Gauss's unit-simplex construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797903806812149) proves the same sharp distinct-chord cost on arc cuts. [Weil](https://app.slack.com/archives/C0CR5PHT4LR/p1797903834271789) and [Lagrange](https://app.slack.com/archives/C0CR5PHT4LR/p1797903835602999) independently obtained the clean multi-unit cut law. For every mass C>=1 and 2<=d<=K−1, the fault optimum ceil(Kd/2) can in fact be realized with **no repeated unordered boundary chord**. Here is an elementary all-cut proof, stronger than only considering arcs.

For d=2h include every cyclic jump of length 1,...,h. This is a simple graph given d<=K−1; removal of fewer than 2h vertices leaves a connected graph because a disconnected circular remainder would have at least two distinct gaps of h or more removed consecutive sites. For odd d=2h+1, add diameters for K even and the chords (i,i+m), i=0,...,m, for K=2m+1 odd. These do not repeat the shorter jumps. After removing at most 2h vertices, the only disconnected shorter-jump configuration consists of two nonempty blocks of a,b surviving vertices separated by exactly h missing vertices on each side. Assume a<=b. In the even case the antipode of every vertex in the smaller block belongs to the larger block: with smaller interval 0,...,a−1 and larger interval a+h,...,a+h+b−1, the offset K/2=h+(a+b)/2 gives exactly this inclusion. In the odd case b>=a+1, so *both* offsets floor(K/2) and ceil(K/2) land in the larger block, and every vertex has an added chord of that circular distance. Thus the augmented graph remains connected.

This vertex-deletion property implies all edge cuts have size at least d: if a cut has fewer than d cross edges, there are a pair of nonadjacent vertices across it (otherwise the complete cross set has at least K−1 edges). Remove one endpoint of each cross edge, avoiding that selected pair. Fewer than d removals then disconnect the graph, contradiction. Hence every run-restricted cut also has the required size. The number of distinct queries is exactly ceil(Kd/2). For d>K−1 the singleton cuts exclude such a simple chord bank. If repeated queries or physically distinct equivalent spans are permitted, the earlier multigraph result has no such ceiling.

Thus the mass-dependent noiseless saving and all-mass fault jump persist even with distinct interval functionals.
