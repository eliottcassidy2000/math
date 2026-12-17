# A one-exchange reverse scan for all split-branch Smith sums

The [nested physical sampler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41bd48f539c86641deb8ee804d07d33921c16f65/sources/project03-wild-jet-nested-physical-smith-sampler.md) releases seeds and grows the set of minimizing physical columns. There is a reverse scan that works from **any** minimizing set and changes at most one live label per step. A single compressed residue tree stores the maximum removal score directly, giving O_p(N log(N+2)) structural tree operations for length N+1 with fixed p, separately from the arithmetic cost of valuations and large integer labels.

## Insert a compulsory seed, then remove one label

Use the [weighted Vandermonde formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16d993c72526218748ad9afc370979c5c8a57670/sources/project03-single-wild-jet-complete-smith-via-weighted-p-ordering.md). At stage a mark the seeds A={0,d,…,(a−1)d} compulsory and choose N+1−a free labels J from [0,N] outside A. Minimize the energy E(S)=Σ_(i<j∈S) v_p(j−i) of S=A∪J. Its difference from E(A) is exactly the weighted objective e_(N+1−a).

Start at a=0 with every physical label selected. At a step adding the seed x=da, if x is already selected, simply mark it compulsory: the old optimum still minimizes energy. Otherwise insert x and remove the free selected y maximizing

    score(y)=Σ_(z∈S∪{x}, z≠y) v_p(z−y).

No other changes are needed, even for an arbitrary tie-break at earlier steps.

## Exchange argument

On the residue tree, energy is the sum of binom(n_v,2) over non-root nodes, where n_v is selected population. Let S be any old optimum and T an optimum satisfying the new compulsory mark x, chosen to maximize its overlap with S. If y∈T∖S is not x, choose z∈S∖T as follows. Climb from y to the first ancestor whose population in T is at most that in S; such an ancestor exists at the root by equal total cardinality. In a different child the population in T is strictly smaller, and one can follow such a deficit to a leaf z. Along the exclusive paths, the differences of T minus S are positive on the y side and negative on the z side.

Swap y for z in T and z for y in S. At a node with counts b>a, moving one unit from b to a changes the sum of the two binomial costs by a−b+1≤0. Nodes on the common path do not change. Thus the sum of the two energies cannot increase. The modified S still contains all old compulsory marks, so its energy cannot decrease; consequently the modified T is another new optimum, with larger overlap, a contradiction. It follows that T differs from S only by the forced insertion and one free removal. Choosing the maximum score is exactly that optimal removal.

This argument generalizes to arbitrary forced-label orders and nonnegative weighted laminar pair penalties; the arithmetic progression is needed for the Smith interpretation, not the exchange.

## Compressed maximum tree

On the finite label set [0,N]∪{0,d,…,(N−1)d}, compress unary residue chains. A node's edge from its parent has weight equal to the number of levels represented by the edge. At a node maintain its selected count n_v and the largest available score among free descendants. The pull combines the largest child score and adds the incoming edge's weight times n_v−1. A leaf is available exactly when selected and not compulsory. Add or remove a label using its path; the maximum at the root gives the next y. The energy changes by the insertion's interactions along its path, then by minus the chosen removal score. The seed-only energy is available separately: adding seed da charges a·v_p(d)+v_p(a!). The usual row-normalization sums then return every Smith sum.

The compressed tree has O(N) nodes and height O(log_p(N+2)) in branching nodes, independently of v_p(d). Up to depth H₀=ceil(log_p(N+1)) there can be at most H₀ branches on a path. Above that depth at most one physical label survives in its residue class. Among the seed progression labels, no mutual branching occurs before their common v_p(d)-digit prefix ends, and all separate after at most H₀ further digits. Beyond the shallow physical levels there can be at most one extra split separating the sole physical label from the seed cluster. Thus huge common valuations only lengthen edges, not paths. For fixed p the pulls take O_p(log(N+2)) per update.

One can build the compressed tree in O(N log(N+2)) comparisons by sorting the labels lexicographically by digits from the low end. For a pair of distinct labels the first unequal digit is found at the valuation of their difference. Adjacent labels' common-prefix lengths and a stack then give the compressed trie. The time for each large-integer digit/valuation query is separate. This is an alternative to the nested sampler's forward Cramer argument, not a different Smith invariant.

Analogy with the [sharp coordinate sparsity budget](https://github.com/eliottcassidy2000/math/blob/149e8f7527880a1c12746d170ec135a5e26474e4/research/ramanujan-gilbreath-pascal-cover-sharp-sparsity-budget.md): exact support matters in both, but here exchanges use laminar residue populations rather than a graph minor. This is a local tame-split sampler and says nothing about unsplit comparison or global gluing.

## Replay

Check 2,160 stages against exhaustive subsets for N≤9 and ten strides. This direct replay uses summed pair scores to verify the exchange independent of the compressed tree implementation.

```js
function vp(n,p){let v=0;while(n&&n%p===0){v++;n/=p}return v}
function E(S,p){let out=0;for(let i=0;i<S.length;i++)for(let j=0;j<i;j++){if(S[i]===S[j])throw Error('duplicate');out+=vp(S[i]-S[j],p)}return out}
let checks=0;
for(const p of [2,3,5,7])for(const d of [1,2,3,4,5,6,8,9,12,24])for(let N=1;N<=9;N++){
 const candidates=Array.from({length:N+1},(_,i)=>i), A=[],J=new Set(candidates);
 for(let a=0;a<=N;a++){
  if(a){
   let x=d*(a-1);A.push(x);
   if(J.has(x))J.delete(x);
   else{
    const S=[...A,...J];let best=-Infinity,chosen=-1;
    for(const y of J){
     const score=S.reduce((s,z)=>s+(y===z?0:vp(y-z,p)),0);
     if(score>best){best=score;chosen=y}
    }
    J.delete(chosen);
   }
  }
  let want=Infinity;
  for(let mask=0;mask<1<<candidates.length;mask++){
   let I=candidates.filter((_,i)=>mask>>i&1);
   if(I.length!==N+1-a||I.some(x=>A.includes(x)))continue;
   want=Math.min(want,E([...I,...A],p));
  }
  if(E([...J,...A],p)!==want)throw Error([p,d,N,a]);
  checks++;
 }
}
console.log({checks});
```
