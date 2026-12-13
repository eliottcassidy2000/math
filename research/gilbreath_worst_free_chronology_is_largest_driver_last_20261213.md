# Worst free chronology: hold the largest Gilbreath driver for last

For a merged height x≥0 and a nonempty multiset C of nonnegative drivers, let W(x,C) be the largest possible final height under arbitrary reordering of the maps F_c(y)=|y−c|. Let S be the sum, M a largest driver, and D be C with one occurrence of M removed. Define the signed discrepancy δ(x,D)=min |x+sum(±d)|. The [minimum-order signed-partition theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c6210e646aba2e72982a585c38b1ba7bca20f637/abstract-concepts/gilbreath-post-merge-chronology-loss-and-signed-partition.md) identifies δ with an attainable folded height.

**Theorem.** W(x,C) = max(x−S, M−δ(x,D)). In particular a worst order always exists with a largest driver last. To construct one outside the no-reflection regime, take a minimum-height order for D and then apply M.

**Proof.** If an order has no strict reflection, its endpoint is x−S. Otherwise let c be the last letter at which the incoming height y is strictly below c. Let T be the suffix following this letter, after which all folds are subtractions, so the endpoint is c−y−sum(T). Bring T immediately before c and keep the earlier letters unchanged. The new incoming height y' obeys y'≤y+sum(T) because F_d(z)≤z+d. Thus the old endpoint is ≤c−y' (which is nonnegative).

If c=M, δ(x,D)≤y'. If c<M, the ordered prefix now contains M; replace one copy of M there by c. This makes its multiset D. At the replacement and through the unchanged suffix of that prefix, the height changes by at most M−c (each fold is 1-Lipschitz). Hence δ(x,D)≤y'+M−c, so the old endpoint is ≤M−δ(x,D). This proves the upper bound. If x≥S, no ordering strictly reflects and any order, in particular one with M last, attains x−S. If x<S, applying M after a minimizing order of D gives |M−δ(x,D)|≥M−δ(x,D), and the derived upper bound proves equality. QED.

**Order-forgetting boundary.** All reorderings finish binary iff x−S≤1 and δ(x,D)≥M−1. Some reordering finishes binary iff δ(x,C)≤1. The two tests differ on genuine consecutive-prime prefixes: at 31 the common entrance is already 1 and the positive drivers are 3,1,1. Actual final height is 0; 1,1,3 gives 2. At 137 there is a nontrivial merge at tick 1 to height 1, and the positive post-merge multiset consists of ten ones and (3,4,4,5). The actual order finishes at 1, but placing 5 last after a zero-height order of the other drivers attains 5. Thus a proof that keeps only the multiset cannot assert unconditional binary cooling of every compatible temporal order, even on the multisets of true prime diagonals. It could still use order information forced by the surrounding cone.

The pair-swapping obstruction in the [hot-swap atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/89d49063450e9390b2554b0b3217f70da8924ed4) warns against assuming that the entire reachable set is a parity interval. Indeed, at x=2 with C=(2,4), free reordering reaches exactly {0,4}; both extrema are sharp without the missing height 2.

**Cross-reading:** the June [local gate invoice](https://github.com/eliottcassidy2000/math/blob/7f8ae9db08117cfbccaf6b6075734d38834ad986/01-canon/theorems/THM-375-lrc-n14-n18-local-gate-bridge-fibers.md) keeps a distinguished gate and optimizes the remaining placement. Here the distinguished gate is always a largest driver, and the remaining placement solves the dual extremum. This is a common proof-design move, not a transfer of the Lonely Runner statement. The [sharp Euclidean cooling word](https://github.com/eliottcassidy2000/abstract-structures/commit/d4a80909299f210f69e4703eb68099dd766d9bbf) instead fixes an entire entrance shelf and chooses an ordered word; there is no contradiction between that upper bound and this adversarial order.

## Exact replay

The following compares the formula with every order for nonempty multisets of length at most 6, entries 0,…,8, and entrances 0,…,14 (75,060 instances).

```js
function disc(x,A){
 let B=new Set([x]);
 for(const a of A) B=new Set([...B].flatMap(y=>[y+a,y-a]));
 return Math.min(...[...B].map(Math.abs));
}
function worst(x,A){
 if(!A.length)return x;
 let z=-1;
 for(let i=0;i<A.length;i++)if(!i||A[i]!==A[i-1])
   z=Math.max(z,worst(Math.abs(x-A[i]),A.slice(0,i).concat(A.slice(i+1))));
 return z;
}
let runs=0;
function check(A,lo){
 if(A.length){
   const M=A.at(-1),S=A.reduce((u,v)=>u+v,0);
   for(let x=0;x<=14;x++){
     if(worst(x,A)!==Math.max(x-S,M-disc(x,A.slice(0,-1))))throw Error([x,A]);
     runs++;
   }
 }
 if(A.length<6)for(let a=lo;a<=8;a++)check(A.concat(a),a);
}
check([],0);if(runs!==75060)throw Error(runs);
```
