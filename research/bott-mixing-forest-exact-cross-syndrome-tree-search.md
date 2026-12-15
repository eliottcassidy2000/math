# A wrong cross-atom read decodes into two tree searches

Continue [the adaptive one-error complete mixing result](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md). The unknown is a binary edge set on a complete graph with a specified odd-degree boundary. Read the complement of a designated spanning forest once. We price the continuation exactly **conditional on a nonzero component syndrome** and one lie total. The all-zero branch is not covered by this theorem.

## Exact theorem

For a tree T and a nonempty subset S of its possible vertices, let d(T,S) be the optimal worst-case number of tree-edge cut questions to locate an unknown vertex of S. A question picks an edge and identifies the side of its cut on which the vertex lies. Thus d(T,{v})=0 and otherwise d(T,S) is the minimum, over cuts splitting S, of one plus the maximum of the two child costs. Write d(T) for the full vertex set.

If the nonzero syndrome names the two omitted tree components A and B, then the exact worst-case number of additional named-edge reads is

```
d(A) + d(B).
```

This includes permission to reread any observed edge. In particular, for paths of lengths a and b measured in vertices, the cost is ceil(log2 a)+ceil(log2 b); for stars it is a+b−2. It is not in general the information bound ceil(log2(ab)): two paths of three vertices each cost four, and an a-vertex star versus a singleton costs a−1.

## Proof

The component syndrome means the lie has already been spent, and was somewhere between A and B. Every one of the |A||B| possible endpoint pairs gives a legal completion: correct that named edge, and solve inside the forest from the prescribed boundary. A tree has a unique completion for any even-total defect vector, by leaf removal. Distinct endpoint pairs give distinct legal graphs.

Fix a baseline candidate (a0,b0). Changing the candidate to (a,b) toggles exactly the tree paths a0→a and b0→b inside the omission forest. Hence a new query of an omitted tree edge asks a cut question in the corresponding tree (with an answer possibly complemented by the baseline). Queries in other components are constant. Rereading a previously observed cross edge between A and B asks whether the candidate is that single endpoint pair; other rereads are constant. Solving the two cut searches separately attains the bound.

For the lower bound, an adversary keeps a rectangle S×R of still-possible pairs. Its potential is d(A,S)+d(B,R). For a tree cut it takes a child whose potential decreases by at most one, by the defining recursion; this also covers cuts constant on the rectangle. For an equality-to-one-pair reread, if the candidate is in the rectangle and the rectangle is nonsingleton, delete its row or column, choosing a side with more than one possible vertex, and answer no. The potential again decreases by at most one: for any distinct choice v in a nonsingleton S, d(T,S) ≤ 1+d(T,S−{v}). Indeed, apply an optimal cut decision tree for S−{v} to S; the answers for v may be routed to a single leaf (extend arbitrary answers on infeasible branches, or use only cuts splitting the current candidate set). At that leaf add the one cut separating v from the other vertex. A purported decoder accepting before the potential reaches zero leaves at least two legitimate graphs unresolved. The path cost follows by cutting consecutive candidate vertices near the middle; the star cost follows because each tree edge isolates just one leaf.

## What this adds to the Bott dictionary

* The known-boundary component syndrome identifies two factors, but the **geometry of the omitted forest** determines the extra reads. Same size and same number of compatible binary lifts need not give the same cost.
* A matching–matching syndrome costs exactly two, and a matching–singleton syndrome exactly one. The three-vertex component permitted by the odd-order truthful-prefix count costs **three** if paired with a two-vertex component. A fixed first-stage bank cannot treat a positive 3×2 syndrome as a two-read event. A fixed bank is not the unrestricted problem: [the independent exact odd-order proof](https://github.com/eliottcassidy2000/math/blob/b3f56c1af925e15a0bdde5922e962b99b95481ce/research/bott-complete-mixing-graph-adaptive-one-error-exact-odd.md) changes the schedule, isolating a triple first, and closes that problem.
* This is a reconstruction statement about binary mixing edges, not all physical gluing coordinates. The [archived staircase/Smith network](https://github.com/eliottcassidy2000/math/blob/b651bd5ea0f7183952696c4fa8e56cc338948714/01-canon/theorems/THM-805-tutte-polynomial-of-the-staircase-smith-network-and-the-harmonic-measure-bridge.md) already separates cycle-rank data from graph shape. Here the extra structure is the available cut decision tree; the rank or number of possibilities alone cannot substitute for it.
* For comparison, the first odd complete case [K5 is already exact](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md) by the transcript counting argument shared in the thread. The result here concerns what happens inside an individual bad-syndrome branch, not a new K5 bound.

## Finite replay

The unrestricted recursion below allows both cut queries and all singleton-pair rereads, with states that need not be rectangles. It agrees with the sum formula for all 64 path/star banks with both sizes 1 through 4.

```js
function tree(n,star){return Array.from({length:n-1},(_,i)=>[star?0:i,i+1]);}
function cuts(n,edges){return edges.map(([s,t],i)=>{let m=1<<s;for(let old=-1;m!==old;){old=m;edges.forEach(([a,b],j)=>{if(i!==j&&((m>>a&1)||(m>>b&1)))m|=(1<<a)|(1<<b);});}return m;});}
function depth(mask,queries,memo=new Map()){
  if(!(mask&(mask-1)))return 0;
  if(memo.has(mask))return memo.get(mask);
  let ans=Infinity;
  for(const q of queries){const a=mask&q,b=mask^a;if(a&&b)ans=Math.min(ans,1+Math.max(depth(a,queries,memo),depth(b,queries,memo)));}
  memo.set(mask,ans);return ans;
}
let cases=0;
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++)for(const s of [false,true])for(const t of [false,true]){
  const A=cuts(a,tree(a,s)),B=cuts(b,tree(b,t)),q=Array.from({length:a*b},(_,i)=>1<<i);
  const endpoint=(m,left)=>{let x=0;for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(m>>(left?i:j)&1)x|=1<<(i*b+j);return x;};
  q.push(...A.map(m=>endpoint(m,true)),...B.map(m=>endpoint(m,false)));
  if(depth((1<<(a*b))-1,q)!==depth((1<<a)-1,A)+depth((1<<b)-1,B))throw Error([a,b,s,t]);
  ++cases;
}
console.log(cases);
```


## The dyadic tree census at the exact odd cutoff

Call a tree with n=2^k vertices **balanced for this search** if d(T)=k. At the first probe, both answer sets must have at most 2^(k−1) vertices. Thus the first edge must bisect the tree, and each half must recursively be balanced. A tree has at most one equal bisection edge: a different edge lies in one of the first halves and has a component strictly smaller than that half on the side away from the first edge. Conversely a recursively bisected tree attains k. This yields a unique recursive hierarchy on every qualifying tree.

On a fixed labeled vertex set let L_n count these trees. Then L_1=1 and
```
L_(2m) = (1/2) binom(2m,m) m² L_m²,
L_(2^k) = (2^k)! 2^(2^k−1−2k).
```
The recurrence chooses the two blocks, the two trees, and one endpoint in each block for the joining edge; the factor 1/2 forgets order. For n=8 this gives 80,640 labeled trees. Independently enumerating all 8^6 Prüfer codes, decoding by removing the least labeled leaf at each step, and testing the recursive bisection criterion gives 80,640 as well.

In the [sharp odd strategy](https://github.com/eliottcassidy2000/math/blob/b3f56c1af925e15a0bdde5922e962b99b95481ce/research/bott-complete-mixing-graph-adaptive-one-error-exact-odd.md), at n=11 the detected-cut branch on the 3+8 split has a five-read allowance after the nonforest edges have been read. The triple always costs two; the eight-vertex bank must cost exactly three. Thus **precisely those 80,640 eight-vertex trees** work with this schedule, even allowing point rereads. This counts alternative omission banks for that branch, not all globally optimal decision trees. It gives a literal labeled recursive gluing hierarchy: the joins are forced by the tree, but their endpoint choices are independent during construction.


## The last parallel batch has a different exact price

The [two-audit Gilbreath comparison](https://github.com/eliottcassidy2000/math/blob/9c3b8179a5b0f367c47a7d0b0f6cdef9ea78ff3a/research/gilbreath-dyadic-two-audit-parallel-batch-exact.md) asks a useful resource question here: after the nonzero syndrome, what if the last set of reads must be chosen before any of its answers arrives? For complete-host components of sizes a,b, the exact final batch costs **a+b−2**. If both sizes exceed one, the only optimal batch is all omitted edges in the two trees, even when rereads are allowed.

Indeed, let i,j be the number of tree edges chosen in the two components. Cutting them gives i+1 and j+1 groups with distinct endpoint signatures. Those signatures partition the ab candidates into (i+1)(j+1) nonempty rectangles. Each reread can distinguish only its one named candidate, so each rectangle of size u needs at least u−1 rereads. Hence the cost is at least
```
i+j+ab−(i+1)(j+1).
```
Increasing either cut count never increases this bound. At i=a−1,j=b−1 it gives a+b−2, attained by reading all the tree edges. For i=a−1−v, j=b−1−w, the excess is v(b−1)+(a−v−1)w, strictly positive when a,b>1 and v+w>0. The contrast with the Gilbreath interval budget is precise: here a new tree edge adds only one component in one factor; rereads split off single pairs. At the odd cutoff the fixed 3+8 branch needs nine parallel reads against five adaptive ones. This is conditional on the same first panel and the nonzero syndrome, not a lower bound for other first panels.
