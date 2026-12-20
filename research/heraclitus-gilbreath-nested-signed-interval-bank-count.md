# Counting the nested signed interval banks on the 47-wheel fixture

[Lagrange's named row-80 optimum](https://github.com/eliottcassidy2000/math/blob/aa8660309a91d858c8ff8a5b4f68c8b86c06029a/research/lagrange-gilbreath-wheel47-exact-interval-deadline-staircase.md) cannot reach the row-88 optimum by deletion. [Euler's bank](https://github.com/eliottcassidy2000/math/blob/9e4061d513e20f805701019916509c7d6a14ce72/research/euler-gilbreath-wheel47-one-nested-optimal-interval-bank.md) can. How flexible is Euler's construction?

**Restricted exact count:** Keep the negative shore at every plateau exactly as in [Shannon's named certificates](https://github.com/eliottcassidy2000/math/blob/d806153a5c1293a0df1ccdf021fc4d270447ef93/research/shannon-gilbreath-wheel47-sharp-interval-deadline-staircase-80-128.md). Require each of its twelve positive marks from the union of plateaus to appear once, in time for every plateau that names it. Pair the two surplus negatives to the same neutral cut 0. There are **1,693,440** distinct full interval banks satisfying these conditions, or **40,642,560** purchase orders when different orders within tied plateaus count separately. These are counts in this signed matching model, not a census of all optimal interval banks with arbitrary endpoints or overlap patterns.

**Proof.** All negative plateau sets are nested. Order negative marks by their first required prefix length (ties arbitrarily). In this order a positive mark's eligible partner slots are precisely the initial segment ending at its *smallest* required prefix length. The sorted positive lengths are 1,3,3,4,10,13,13,14,14,14,14,14. In increasing-deadline order, all previously occupied slots are within the current eligible set. At zero-based index i there are thus exactly length−i choices, independently of the earlier placements. The factors are 1,2,1,1,6,8,7,7,6,5,4,3; unused slots pair to 0. The distinct interval set remembers each assignment because its negative endpoint is unique and belongs to a disjoint shore. Within ties the negative order can be permuted by 2!·2!·3!=24. Each such order gives another valid purchase order of each full set. Every prefix at a plateau pins all its named marks: endpoints have opposite possible displacement signs, so agreement modulo 3 forces both shifts to vanish. The finite lower bounds already prove optimality of these prefix sizes.

Two pairs are forced even among all these banks: (224659,149686) at the first purchase and (31554,157674) by the fourth. The two middle positives can trade partners freely across slots two and three. This precisely distinguishes unique **retirement for a chosen bank** from uniqueness of the bank that realizes the schedule. Ordered groups, not a unique pairing, carry the nested structure.

Replay against the published `plateaus` array:
```js
const P=new Map(),N=new Map();
for(const {k,bank} of plateaus)for(const [x,s] of bank){
 const M=s===1?P:N;M.set(x,Math.min(k,M.get(x)??Infinity));
}
for(const {k,bank} of plateaus)
 if([...N].filter(([,d])=>d<=k).map(([x])=>x).sort().join()!==
    bank.filter(([,s])=>s===-1).map(([x])=>x).sort().join())throw Error("negative nesting");
const d=[...P.values()].sort((a,b)=>a-b), A=d.reduce((a,x,i)=>a*BigInt(x-i),1n);
const B=[...new Set(N.values())].map(k=>[...N.values()].filter(x=>x===k).length)
 .reduce((a,n)=>{for(let j=2;j<=n;j++)a*=BigInt(j);return a;},1n);
if(P.size!==12||N.size!==14||A!==1693440n||A*B!==40642560n)throw Error("count");
```

Hall's condition in this prefix model is simply that the i-th smallest positive deadline is at least i (one-based). So one extra early positive can destroy a nested certificate even when it does not change the separate minimum bank sizes; changing the signed shores can restore feasibility. This is a finite acquisition result, not a proof of Gilbreath.
