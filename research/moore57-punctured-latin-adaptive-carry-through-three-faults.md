# Sharp adaptive carry budgets for the punctured Latin chart, through three faults

In the named, known-owner three-bit chart all twelve two-literal carry queries are available. Equivalently a query marks exactly one edge of the cube of eight possible orientations. Reports are binary and can lie; repeats count as separate reads. **For zero, one, two, or three wrong reports, the exact worst-case adaptive costs are 4, 8, 12, 16.** In particular, the fixed-bank odd-distance surcharge disappears, and feedback saves two further reads at one error (8 rather than 10). No upper-bound claim for larger budgets or for physical edits to a Moore graph. The [concurrent all-zero adversary](https://github.com/eliottcassidy2000/math/blob/6c574634ac4cf1eb31957053e7deedb98c947033/research/moore57-punctured-carry-all-zero-uniform-lower-bound.md) proves the lower bound 4(L+1) for every L: each all-zero reply spends one unit of mismatch in each parity class, so below that threshold each class retains a candidate.

## Exact recurrence and certificate

Keep disjoint masks V_i of candidate words whose truthful transcript disagrees with the delivered transcript exactly i times (i=0,...,L). For each query and each possible reply let Z be the mask honestly giving that reply. The new V_i is (V_i intersect Z) union (V_{i-1} minus Z). No other state information is needed, even for adaptive lies. A state is solved precisely when its union has at most one word. A depth n state is solvable iff some query sends both reply branches to solvable depth n-1 states. This gives a strategy as well: retain the first successful query stored in the memo.

For pruning, with n questions left, a word in V_i has precisely sum_{j=0}^{L-i} binom(n,j) continuations consistent with it. To see this, pad a strategy to depth n, and select the positions of future lies; truthful answers are then defined successively even for adaptive queries. Distinct choices yield distinct paths for a fixed word. If the total over words exceeds 2^n two words must share a leaf, so prune. The exact recurrence checks all twelve queries otherwise. For L=0,1,2,3, running the code checks the immediately smaller budget and the attaining budget. The numbers of memoized states, excluding pruning and terminal cases, for these two budgets are respectively 21/10, 1923/176, 35568/3704, 273551/22040.

```js
const queries=[];
for(let i=0;i<3;i++) for(let j=i+1;j<3;j++)
 for(let a=0;a<2;a++) for(let b=0;b<2;b++){
   let m=0;
   for(let x=0;x<8;x++) if((x>>i&1)===a && (x>>j&1)===b) m|=1<<x;
   queries.push(m);
 }
const pop=x=>{let n=0;while(x){n++;x&=x-1}return n};
function solve(L,t){
 const memo=new Map();
 function go(v,n){
   if(pop(v.reduce((a,b)=>a|b,0))<=1)return true;
   let w=0,c=1;
   for(let j=0;j<=L;j++){
     w+=c*pop(v[L-j]);
     c=j<n ? c*(n-j)/(j+1) : 0;
   }
   if(w>2**n||!n)return false;
   const k=[n,...v].join();
   if(memo.has(k))return memo.get(k)!==-1;
   for(const m of queries){
     const child=z=>v.map((x,k)=>(x&z)|((v[k-1]||0)&(255^z)));
     if(go(child(m),n-1)&&go(child(255^m),n-1)){
       memo.set(k,m);return true
     }
   }
   memo.set(k,-1);return false;
 }
 return [go([255,...Array(L).fill(0)],t),memo.size];
}
for(let L=0;L<=3;L++){
 const lo=solve(L,4*L+3),hi=solve(L,4*L+4);
 if(lo[0]||!hi[0])throw Error(L);
 console.log(L,lo,hi);
}
```

## An ordinary-count sign correction

For the separate [ordinary-count fixed bank](https://github.com/eliottcassidy2000/math/blob/30ceb73c857cd753222a2b607c81576648a99667/research/moore57-latin-ordinary-distance-multiples-and-gap.md), distance **two costs seven**, not six. Complementary signed sums on a matched pair distinguish its joint reversal in exactly one report: 00 vs 11 ties the opposite-literal query, while 01 vs 10 ties the same-literal query.

Singleton flips force degree at least two. At six reports the comparison multigraph is 2-regular (parallel edges allowed, no loops); flip every bit on one component. The cycle's sign constraints can always be satisfied except at possibly one edge, so the input pair can differ in at most one output. For seven use a triangle 0-2-4-0 and a quadrilateral 0-3-1-5-0, where bundles are {0,1}, {2,3}, {4,5}. Use ordinary unsigned sums on the triangle and on three edges of the quadrilateral, and opposite literals on the fourth quadrilateral edge. Each cycle is sign-frustrated and they have no shared edge. A flip on a proper nonempty subset crosses at least two edges since the comparison graph is connected and bridgeless; a global flip changes at least one answer per cycle. For distance one, six reads remain sharp: each component must contain a frustrated cycle, so there are at least six edges, and two disjoint unsigned triangles attain it. At distance three the exact cost is **nine**: take a six-cycle with opposite signs on both copies of each alternating edge, and ordinary one-copy queries elsewhere. A smaller proper cut has weight two only if it uses both single-copy boundary edges and contains an entire doubled pair, which contributes one more changed answer; the full reversal changes one per doubled pair. The old ten-read lower bound wrongly excluded doubled edges using only their cut contribution. [Concurrent corrected proof](https://github.com/eliottcassidy2000/math/blob/65804c77f947074101d987d3ec729e8dad0b74cc/research/moore57-latin-ordinary-distance-multiples-and-gap.md). The fixed ordinary costs at distances 1,2,3 are 6,7,9.

## Connections

- [Fixed punctured cube-edge weights](https://github.com/eliottcassidy2000/math/blob/7ff8129d0f75af44e153bc155a705c54098887f3/research/moore57-six-star-latin-noisy-fixed-carry-budgets.md): fixed balance counts a selected edge globally; feedback only balances continuation mass on the reachable histories.
- [Joint Kummer charts](https://github.com/eliottcassidy2000/math/blob/c32339b42f1c827212b5e5b6be84154a300d83fd/05-knowledge/results/kaczynski_joint_kummer_newton_height_20261212.md): keep every discrete saturation stratum; here strata track exact disagreement depth, rather than just the plausible words.
- [Guarded Turing update](https://github.com/eliottcassidy2000/math/blob/fff9930459e1c9ab223e63611e0635954f6c2209/05-knowledge/results/shannon_turing_zeckendorf_local_guarded_tournament_codec_20261212.md): the local transition is permitted only with the previous-layer guard. Forgetting that guard in the recurrence counts a lie for free.
- [Guarded Ferrers central slice](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md): a marked fixed digit identifies the edge fiber; unmarked end parity would instead quotient together absolute orientations.
