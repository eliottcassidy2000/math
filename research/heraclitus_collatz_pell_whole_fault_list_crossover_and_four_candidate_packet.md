# Two, three, or four live Pell candidates after faulty whole reports

[Neményi's adaptive triangle packet](https://github.com/eliottcassidy2000/math/blob/38409574e62847ccd59d86eb00139b67d992230a/research/collatz-pell-triangle-adaptive-bit-budget-majority.md) treats one wrong whole report among three fixed folds. With more wrong whole reports, the last packet can actually get cheaper. This concerns a fixed first bank of distinct centers, followed by a transcript-aware binary packet from an injective observer. Budgets in the two rounds are independent.

Let r be the number of whole replies received (ignore flagged whole-reply erasures), w the allowed wrong whole replies, and k=r−w>0. Every candidate must match at least k positions. Use either the one-branch reflection menu j↔c−j, or the [branch-blind 199/601 menu](https://github.com/eliottcassidy2000/math/blob/17bc6a7b0c2197c36af58fbe0b1df8ba4c7ecd7a/research/collatz-folded-pell-reads-sharp-adversarial-error-and-erasure-budget.md), where matches across distinct candidates occur only between branches. The centers are distinct in either model. Write A_j=binom(j,2) in the first menu and A_j=floor(j²/4) in the branch-blind menu.

## Exact changes in list size

A reply matches at most two candidates. No distinct candidates can match together at two positions, because the matching center is the sum of their phases. So if j candidates survive, then
```
j k ≤ 2r;   j k − A_j ≤ r.
```
The latter inequality counts shared positions once; in the branch-blind model all shared edges form a bipartite graph. In particular:

* If r≥2w+2, there is at most one candidate. If r≤2w+1, a pair is possible: use a common label at one center if needed and split all other replies between the pair.
* For k≥2 and r≥3, a triple is possible **iff** 3k−A_3≤r. On the known branch, choose any three centers and solve for the three phases having them as their pair sums; 2 is invertible on the odd board, so the phases exist and are distinct. Report the three edges, then give each phase k−2 unshared supports. On the branch-blind board, use a two-edge star at two different centers around one opposite-branch phase; then give its center k−2 unshared supports and each leaf k−1. These constructions exactly use the number of positions claimed.
* If 5k>2r or 5k−A_5>r, there cannot be five candidates. This is enough to settle the exact binary packet cost wherever there is a triple and the maximum is at most four.

For illustration, **with r=2w+1 and w≥2, both menus leave at most two candidates**. This contrasts with three whole replies and one lie on a known branch, which can leave a triangle. Another contrast: six whole reports with three lies can leave four phases on a known branch, but only two when the unknown is branch-plus-phase on the 199/601 menu. On a fixed branch the four-phase equality case is exact: all six reports must be pair supports. The six centers can carry four phases iff they admit a partition into three pairs with one common sum E (opposite edges of K4). Sufficiency: use one center a,b,c from each pair and put one phase at (a+b+c−E)/2 and the other three at a,b,c minus that phase. Distinct centers ensure distinct phases. With more centers but r=4k−6, this criterion applies to any six of the supplied centers, and the remaining positions can be filled with singleton supports. No such K4 graph occurs in a bipartite two-branch menu.

## Last-packet budget

Let t be the bit lies and s the flagged bit erasures in the final adaptive packet. If the worst first-round list is exactly two, the exact last cost is 2t+s+1: ask a separating bit until there are enough nonerased replies; the adversary can erase s and split the first 2t disagreements. If the worst list has at least three and at most four, the exact cost is **3t+s+2**, even when four really survive. The lower bound is Neményi's majority adversary restricted to any three of them. For the upper bound, assign up to four candidates the four even-parity 3-bit strings and repeat them t times, then append two distinct identifier bits. The minimum nonerased distance is 2t+1. After a flagged erasure reroute that logical predicate to an unused slot. The clock supplying the final address must be injective on the candidate list; the correct encoder is allowed to use the transcript. No global fixed-encoder claim or statement about Collatz first descent follows.

## Exact replay: identical first banks, different surviving lists

```js
const q=7, mod=x=>(x%q+q)%q;
function peak(r,w,blind){
 const n=blind?2*q:q,S=Array.from({length:n},(_,i)=>i);
 const label=(i,c)=>blind?(i<q?i:mod(c-(i-q))):Math.min(i,mod(c-i));
 let peak=0;const scores=new Int16Array(n);
 function rec(c){
  if(c>r){peak=Math.max(peak,S.filter(i=>scores[i]>=r-w).length);return;}
  for(const y of new Set(S.map(i=>label(i,c)).concat(q))){
   for(const i of S) scores[i]+=+(label(i,c)===y);
   rec(c+1);
   for(const i of S) scores[i]-=+(label(i,c)===y);
  }
 }
 rec(1);return peak;
}
for(const [r,w,a,b] of [[3,1,3,2],[5,2,2,2],[6,3,4,2]]){
 if(peak(r,w,false)!==a||peak(r,w,true)!==b)throw Error("observed lists");
}
```
