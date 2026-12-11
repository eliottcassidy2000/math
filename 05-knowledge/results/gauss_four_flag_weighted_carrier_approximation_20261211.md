# The whole weighted four-flag carrier has the approximation difficulty of general perfect matchings

**Theorem.** With at most four flags, proper blocks of size at most three, and binary-encoded nonnegative rational edge prices, approximate counting of minimum-cost carriers is approximation-preserving equivalent to counting perfect matchings in general graphs. In particular, the reduction does not require shared-twice sides, equal prices, or a unique external connector. It does not assert an FPRAS for general perfect matchings.

The reverse direction is [Euler's shared-twice embedding](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797005586722159?thread_ts=1796855245.499679): first split each arbitrary vertex of degree d into the odd path on 2d−1 sites with external ports at odd positions, then use the four-flag strips on the resulting subcubic graph. Exactly one port per path is matched externally, and the rest of that path has a unique perfect matching. A forced-edge peel and a feasibility test handle degree one and zero. The forward direction extends the [four-flag optimization](https://github.com/eliottcassidy2000/math/commit/64344edbfa6ed4e652868875163a999f8ef02b6b) without collapsing equal-price choices.

## 1. Carry multiplicity beside price

At every component boundary S (empty, one or two used ordinary triangles), keep the optimal saving f(S) and the number m(S) of ways attaining it. Replace each DP value by a pair (saving, multiplicity): multiply counts on independent pieces and add counts on saving ties. Discard infeasible states. A seam subset has a unique state description; for a cycle the closing seam has a single conditioning value per solution. Shared arms are charged once.

For each nonempty state use the matching edge from the optimization proof, now with primary price f(S)−f(empty) and multiplicity m(S)/m(empty). **Keep zero-price choices**: omitting them was harmless for finding a carrier but not for counting carriers. Negative gains can still be discarded because replacing them by the empty state strictly improves the score and cannot create a collision. Keep distinguishable parallel edges, even if prices and multiplicities are equal. A matching chooses at most one nonempty state from each component, and occupies each ordinary triangle at most once. Thus the sum of multiplicity products over maximum-price matchings, times the product of m(empty), counts exactly all cheapest internal carriers.

For every cardinality r attaining the global optimal price, add n−2r mutually nonadjacent dummy vertices, linked at price zero and multiplicity one to all old vertices. Perfect matchings in this instance correspond to r-edge matchings with the fixed inflation factor (n−2r)!. Test primary optima exactly, divide by this factor, and sum over qualifying r. It remains to count weighted perfect matchings of optimal *primary price*, with independently specified positive multiplicities.

## 2. A marked-port recursion removes large primary prices

Use the [weighted blossom dual](https://drops.dagstuhl.de/storage/00lipics/lipics-vol107-icalp2018/LIPIcs.ICALP.2018.97/LIPIcs.ICALP.2018.97.pdf#page=4). It provides a polynomial-time optimal dual whose strictly positive odd-cut support is laminar (two supported sets are disjoint or nested). Complementary slackness gives the exact counting constraints: use only tight edges and cross each supported odd set exactly once. This is why merely deleting nontight edges need not suffice. No large primary cost is exponentiated.

Build the inclusion tree, with the entire board as an even root; add missing vertices as singleton children. For each proper node B and each vertex v in it, store the count inside B conditional on its unique exit at v. Form a quotient whose sites are B's immediate children. An actual tight edge uv between children C and D gets multiplicity equal to its original multiplicity times the two counts in C,D conditioned at u,v. A singleton has conditional count one. Sum multiplicities for parallel quotient edges. To compute B's count conditional at v, remove the child containing v, multiply by that child's count at v, and count weighted perfect matchings on the other quotient sites. At the root remove nothing. The bijection follows because each immediate child must be crossed once: all children except the marked one pair internally, and that child uses the inherited exit. The chosen actual edge, not just its endpoint bags, determines the marks for the next recursion.

There are polynomially many node/port queries. Exact zero detection uses ordinary matching on the positive support. For positive queries use relative error O(epsilon/n) per inclusion-tree node, allocating failure probability over all queries. Any term in the fully expanded recursion uses at most one state at each node, so the relative errors add in logarithmic scale over O(n) factors, independent of how many terms are represented. All further additions have positive coefficients. Multiplicities have polynomial logarithmic range (each exact conditional count is a sum of at most exponentially many products of binary-input rational weights); intermediate approximations can be rounded to polynomial bit precision within the same error budget.

## 3. Binary multiplicities need only logarithmic gadgets

For each oracle query clear denominators by a common factor L, dividing the result by L raised to the common number of edges in a perfect matching. An integer multiplicity W is simulated with O(log W) vertices, not W parallel edges. Form an acyclic digraph with W paths from s to t by reading binary digits: prepend a new source with two disjoint two-edge branches to the old source to double the count, and add an arc directly to t if the digit is one. Make a left and right copy of each vertex; give x_L an identity edge to x_R and an edge to y_R for each arc x→y. Attach the two original endpoints to s_R and t_L respectively. Without attachments, only the identity matching exists, since a nonidentity permutation would contain a directed cycle. With both attachments, the matching is a directed s-to-t path and identities elsewhere. Exactly one attachment is impossible by balance of the two shores. This gadget gives a parsimonious weighted-perfect-matching reduction with polynomial encoded size.

## 4. External ties, including zero prices

Every feasible internal carrier contracts the same internal host components. Any zero-price external edge whose endpoints are now identical is an independent optional choice; positive loops are never used. In the resulting external multigraph, each connected component of the zero-price subgraph must be connected using its zero-price edges. Otherwise an omitted zero edge crossing a split can replace a positive edge on the current connecting path and lower the price. Hence independently count connected spanning subgraphs of each zero component. This is its [all-terminal reliability at retention 1/2](https://doi.org/10.1137/18M1201846) times 2 raised to its edge count, and has an FPRAS. If a simple-graph oracle is used, replace a parallel bundle of size k by one edge retained at probability 1−2^(−k), keeping the same reliability and using the original number of edges in the scaling.

Contract these zero components. Positive prices mean every optimum remaining connector is a tree. Count the cheapest trees exactly: at each Kruskal price tier contract all cheaper connectivity, split the tier into connected components, and multiply their matrix-tree counts, retaining parallel-edge labels. Higher tiers see the same contracted components regardless of the choices at the current tier. The internal count and all external factors multiply, with polynomial relative error allocation. This covers nonnegative prices including ties throughout.

## Exact replay of the marked-port step

The following checks 1,300 weighted ten-vertex cases with nested and disjoint odd sets, sparse supports and ties. It compares the conditional factorization directly with exhaustive enumeration of all weighted perfect matchings obeying the cut conditions. Sixteen cases have exact zero.

~~~js
let seed=92394;
const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
const A=(n)=>Array.from({length:n},(_,i)=>i);
function sum(R,W){if(!R.length)return 1n;let t=0n;for(let i=1;i<R.length;i++)t+=W[R[0]][R[i]]*sum(R.slice(1,i).concat(R.slice(i+1)),W);return t}
function count(N,H,E){
  let table=new Map;
  function doSet(S,root=false){
    let children=H.filter(T=>T!==S&&T.every(v=>S.includes(v))).filter((T,_,Q)=>!Q.some(U=>U.length>T.length&&T.every(v=>U.includes(v))));
    children.forEach(T=>doSet(T));
    let bags=children.concat(S.filter(v=>!children.some(T=>T.includes(v))).map(v=>[v]));
    let owner=v=>bags.findIndex(B=>B.includes(v)), get=(B,v)=>B.length===1?1n:table.get(B).get(v);
    let W=bags.map(B=>bags.map(C=>B===C?0n:B.reduce((r,u)=>r+C.reduce((s,v)=>s+E[u][v]*get(B,u)*get(C,v),0n),0n)));
    if(root)return sum(A(bags.length),W);
    table.set(S,new Map(S.map(v=>[v,get(bags[owner(v)],v)*sum(A(bags.length).filter(i=>i!==owner(v)),W)])));
  }
  return doSet(A(N),true);
}
function brute(R,H,E,P=[]){if(!R.length){return H.every(S=>P.filter(([u,v])=>S.includes(u)!==S.includes(v)).length===1)?1n:0n}
 let q=0n; for(let i=1;i<R.length;i++)if(E[R[0]][R[i]])q+=E[R[0]][R[i]]*brute(R.slice(1,i).concat(R.slice(i+1)),H,E,[...P,[R[0],R[i]]]); return q}
let n=10,z=0;
for(let i=0;i<1300;i++){
 let H=[[0,1,2],[0,1,2,3,4],[5,6,7]], E=A(n).map(()=>A(n).map(()=>0n));
 H=H.filter(()=>rand(4)>0);
 for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)E[j][k]=E[k][j]=BigInt(rand(5));
 let x=count(n,H,E);if(x!==brute(A(n),H,E))throw Error(i);if(!x)z++;
}
console.log({trials:1300,zero:z});
~~~
