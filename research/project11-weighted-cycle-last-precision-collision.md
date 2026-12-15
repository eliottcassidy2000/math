# The last precision where unequal scalar cycle savings hide parity

The [unequal Smith packet note](https://github.com/eliottcassidy2000/math/blob/0c464a7253bc94ea202dd9a609b8df9074ebe0f7/research/project11-weighted-cycle-repair-dominant-hub-read-budget.md) shows that the weighted saving sometimes recovers cycle parity. For any fixed positive-rank scalar family, there is an exact sharp **last possible collision precision**, computed just by sorting the integral valuations. No new common slot or genericity assumption is needed.

## Scalar last collision
Let the m scalar integral edge valuations be a₁≤⋯≤aₘ=M (known). Work at an integer precision N>M, so all scalar image lengths N−aᵢ are positive. Put d=m−1 and q=floor((d−1)/2). Sort the remaining list after removing one maximal label, and put
```
D = (sum of largest q+1 remaining valuations) − (sum of smallest q remaining valuations).
```
If D≤M, the weighted repair value determines the exact cycle count at **every** N>M. If D>M, then N=D is the last precision at which two different cycle counts can give the same weighted repair, and at that precision their parities can already differ. In particular the sharp fixed budget m²−3m+3 for the weighted-only query is guaranteed at every N>max(M,D), as is the adaptive bound binom(m,2). Here “sharp last collision” describes recovery of cycle count from the scalar answer; it does not claim that the fixed query bound must drop at D.

Proof. The permutation saving is a sum of N−aᵢ over the cycle-maximizing labels, choosing one to represent each maximum. Choose the removed maximal label as representative of its own cycle when tied. Conversely every subset of the d other labels can appear as the rest of the representative set: make those labels singleton cycles and put all remaining labels in the maximal label's cycle. Drop the known term N−M. For two such subsets cancel their intersection. If their sizes differ by h>0, equality is equivalent to
```
h N = sum_{i in A} a_i − sum_{j in B} a_j,   A and B disjoint, |A|−|B|=h.
```
For excess one, the largest right-hand side is D: at fixed |B| use the largest |B|+1 and the smallest |B|, and increasing |B| up to q can only increase the value (each newly added largest-side entry is at least its newly added smallest-side counterpart). If h>1 and a collision occurs at N>M, delete any h−1 entries from A. Their valuations are <N, so the resulting excess-one difference is strictly greater than N. Hence all collisions lie at or below D. At N=D>M the two extreme subsets realize a collision with excess one. For example valuations 0,0,K,K,K,K with K>0 collide at N=3K, although every edge has become live already at N>K.

Parity recovery supplies the fixed lower bound through the [original mod-four unread-cycle argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bdfbe64867a61e1868a489bae1087e4090436341/notes/project11-cycle-repair-exact-fixed-adaptive-read-budget.md) and [the bipartite bound of Győri et al.](https://arxiv.org/pdf/2312.09999#page=7). The minimum-valuation hub is length-maximal, giving the matching fixed upper bound.

## Multiple Smith slots: two depths, and an exact book repair
For vectors of common rank r, use fixed integral valuations a_{ik} ordered by Smith slots. Beyond the largest valuation, the weighted saving is
```
S(N) = N r c(σ) − sum_{C,k} max_{i in C} a_{ik}.
```
Thus two consecutive saturated precisions recover cycle count from the difference regardless of profile crossings, and the standard fixed lower bound holds for any bank required to recover the whole precision profile. A single depth with N r > Σ_{i,k} a_{ik}, as well as saturation, also suffices because the offset is between zero and that sum. Common rank matters for the slope; with missing slots it need not be proportional to the cycle count.

For a particular hub h in the unread book, the exact number of **extra** fixed reads needed to recover all depths is m−1−L_h, where L_h is the largest class of leaves whose multisets
```
{ min(a_{hk},a_{ik}) : k = 1,...,r }
```
agree (allow infinity valuations for absent slots and keep a fixed padding length). This also works at selected depths if one groups by equality of the corresponding numerical maximum-length sums instead. Indeed an intact arm can switch with any other intact arm. The ambiguity preserves all precisions iff their hub–leaf maximum-length sums agree as functions of depth. Such a sum has discrete derivative counting how many coordinatewise minimum valuations have turned on, proving the multiset test. Two surviving arms in different classes would give an indistinguishable transposition pair with different output. So all intact arms must lie in one class, and reading one entry in each other arm suffices. This is an exact repair **within the named book**, not a global claim that every best fixed bank comes from a book.

Archive parallels: [distinct Catalan subset-sum certificates](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff) group subsets by the collision that the observer can actually see; [the binary carry accounting](https://github.com/eliottcassidy2000/math/commit/27f95f18abaace8afd24fa2804ea7a1fc92eab26) separates crossing a threshold from merely moving the labels; [the truncated square-sum star register](https://github.com/eliottcassidy2000/math/commit/ddafc70e40fb9de213144507f0d89d6eeb2c59e2) is another example where a short sorted register replaces a direct search in a much larger witness space.

## Small exhaustive scalar check
```js
let cases=0;
function test(a){
 const d=a.length-1, M=a[d], q=Math.floor((d-1)/2), v=a.slice(0,-1);
 const D=v.slice(d-q-1).reduce((s,x)=>s+x,0)-v.slice(0,q).reduce((s,x)=>s+x,0);
 let last=M, opposite=false;
 for(let N=M+1;N<=a.reduce((s,x)=>s+x,0)+1;N++){
  const S=new Map;let clash=false, parity=false;
  for(let b=0;b<1<<d;b++){
   let s=0,k=0;for(let j=0;j<d;j++)if(b>>j&1){s+=N-v[j];k++;}
   const U=S.get(s)??new Set;
   if([...U].some(t=>t!==k))clash=true;
   if([...U].some(t=>((t^k)&1)!==0))parity=true;
   U.add(k);S.set(s,U);
  }
  if(clash){last=N;opposite=parity;}
 }
 if(last!==Math.max(M,D)||(D>M&&!opposite))throw Error(a);
 cases++;
}
function go(a,m){if(a.length===m){test(a);return;}
 for(let v=a.at(-1)??0;v<=4;v++)go([...a,v],m);
}
for(let m=2;m<=7;m++)go([],m);
```
