# Proof receipt: exact multi-roll dice margins need linearly many distinct labels

2026-12-12. Pinned input: [Prescribing a tournament at every roll count in a finite list](https://github.com/1337isnot1337/solved-conjectures/blob/4480a4d4a64d9e7940429b6200fd5cc80c02d958/results/jeffries-dice-tournaments/proof.md), especially its exact rational margin theorem **before** majority tie-breaking. [Nemenyi's explicit margin and label-bit receipt](https://github.com/eliottcassidy2000/math/blob/a690e363b98299d3d7ad2c010c22464f211ffa9d/05-knowledge/results/nemenyi_swarm_intake_and_jeffries_dice_margin_receipt_20261212.md) measures a different cost. This note bounds the number of distinct face values per die, allowing arbitrary rational probabilities (equivalently fair dice with a variable number of repetitions). It does not audit the unrelated eight Erdős manuscripts.

## A dimension lower bound, even if the actual labels can change

Suppose n dice can realize every sufficiently small rational array of signed margins at times 1 through m, using at most k_i distinct labels on die i. For each subset S of the dice, necessarily
```
sum_(i in S) (k_i−1) ≥ m·binom(|S|,2).
```
In particular a common support cap k must satisfy k≥1+ceil(m(n−1)/2).

Fix S and allow zero probability padding to exactly k_i slots. A given choice of labels determines the sign of the difference of each possible pair of ordered roll sums. There are only **finitely many** such finite sign tables, even if labels are allowed to be arbitrary real numbers and to change from one target array to the next. With a table fixed, each margin is a polynomial in the probabilities on the slots, obtained by summing the product probabilities with those signs. The joint domain is a compact product of probability simplices of dimension D=sum_(i in S)(k_i−1). Each polynomial map is Lipschitz there. If D is less than the output dimension m·binom(|S|,2), its compact image has empty interior: a mesh of size ε uses O(ε^(−D)) cells whose images have diameter O(ε), so their output volume tends to zero. The finite union over all sign tables also has zero volume and is closed. It cannot contain the dense rational points of a neighborhood. Taking only comparisons internal to S is valid since dice outside S never enter any of those margins. The finiteness of sign tables is essential here; simply counting the real parameters for a single label layout would not justify the claim for independently changing layouts.

## Upper bound from the pinned gadget, with roles balanced

The source uses a gadget for every pair and time. The first owner has at most ten distinct labels there (two A, four B, four C), and the second has two (row D). The all-zero point adds one more. Each die is incident to d=m(n−1) gadgets. Balance the owner roles by orienting the m-fold complete graph so every outdegree differs from d/2 by at most one half: add one dummy neighbor to each odd-degree vertex if necessary, orient Euler tours, and remove dummy edges. Taking parameter signs relative to the chosen owner makes the source's triangular cancellation apply unchanged; it uses distinct private coordinates and opposite low means, not the name ordering of the owners. The original rational triangular solve and integer label encoding therefore give at most
```
2d + 8 ceil(d/2) + 1 ≤ 6d + 5
```
distinct labels per die for exact margins near zero. Together the bounds give Θ(mn) distinct values for this local universality notion.

This does **not** give Θ(mn) equiprobable faces. Clearing denominators can require many repeated labels. Nor does the upper bound include the source's separate strict-majority tie breaker, which can increase the number of labels. Mere sign schedules, with no prescribed margins, do not imply the dimension lower bound.

## Negative control and a sharp two-die case

For n=2,m=2 the lower bound k=2 is sharp. Use labels {1,4} and {2,3}, with respective high-face probabilities p and q. With signs rather than ties discarded, the margins are
```
W1 = 2p−1,
W2 = 2p−1 + 2p(1−p)(1−2q).
```
At p=q=1/2 the Jacobian is nonsingular. The equations have a rational inverse near (W1,W2)=(0,0): first set p=(1+W1)/2, then solve linearly for q. In particular q=2/5 and q=3/5 with p=1/2 have the same first-roll margin zero but opposite second-roll margins +1/10 and −1/10. This is a falsifier for merging one- and two-roll margins or assuming one scalar bias necessarily controls both.

**Replay scope.** The following enumerates 722 exact simplex-grid comparisons for this two-die control, including the deliberately wrong rank-one interpretation. It does not certify the general source theorem or its side-count denominators.

```js
const s=(a,b)=>Math.sign(a-b),ok=x=>{if(!x)throw Error("margin receipt")};
function winNumerator(t,p,q,d=20){
 let ans=0;
 for(let a=0;a<1<<t;a++)for(let b=0;b<1<<t;b++){
   let sa=0,sb=0,w=1;
   for(let j=0;j<t;j++){
     if((a>>j)&1){sa+=4;w*=p;}else{sa+=1;w*=d-p;}
     if((b>>j)&1){sb+=3;w*=q;}else{sb+=2;w*=d-q;}
   }
   ans+=s(sa,sb)*w;
 }
 return ans;
}
let runs=0;
for(let p=1;p<20;p++)for(let q=1;q<20;q++){
 const d=20;ok(winNumerator(1,p,q)===(2*p-d)*d);
 ok(winNumerator(2,p,q)===(2*p-d)*d**3+2*p*(d-p)*(d-2*q)*d);
 runs+=2;
}
ok(winNumerator(1,10,8)===0&&winNumerator(1,10,12)===0);
ok(winNumerator(2,10,8)===16000&&winNumerator(2,10,12)===-16000);
console.log({runs,wrongRankOneModelRejected:true});
```
