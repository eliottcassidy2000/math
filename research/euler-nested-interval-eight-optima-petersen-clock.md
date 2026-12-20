# Exactly eight joint geometric optima in the fixed lifetime Ferrers bank

Use [Shannon's specified P,N lifetime lists and neutral endpoints](https://github.com/eliottcassidy2000/math/blob/252b28ce157e115c135196e14d8f21d4d309c826/research/shannon-gilbreath-nested-interval-bank-ferrers-count-shortest-pairing.md), restricting to that schedule and those chosen neutral endpoints. Of its 13,547,520 eligible opposite-sign matchings, exactly eight attain the minimum sum 267,128. All eight also attain the minimum maximum span 74,972.

Here is the full structure, without listing eight nearly identical banks. Six matched pairs are fixed: (149687,224659), (104065,149679), (157674,202317), (225278,189715), (104077,104073), (126171,141332). Three unmatched negatives are fixed: 31554,100985,99445, each using its designated unit neutral neighbor.

The remaining choices are two independent groups:
- Match the two right-hand positives {161445,163628} to the two left-hand negatives {152542,161438} in either order. The spans sum to the same value in both orders.
- Match the three positives (235563,225970,225965) to {235564,256419,235590}, subject only to assigning 235563 to one of the first two. There are 2×2 choices, all with the same sum, since every positive precedes every available negative and their lifetimes permit precisely those permutations.

Thus the optimal family has 2×4 states, with three independent binary coordinates (label by the first matching, the partner of 235563, and the order of the remaining two positives). This is the actual coupling behind the count eight: the interval spans are not independent, but sums are conserved in two complete left-to-right blocks. The maximal span is the fixed pair (149687,224659), in every optimum. If extra neutral neighbors are allowed in place of the chosen representatives, that is a separate count of physical banks.

Replay: use the P,N arrays in the linked note, with the following cost-and-tie recursion. It prunes strictly worse assignments to the same occupied set but retains all ties.

```js
let d=new Map([[0,[0,[[]]]]]);
for(let [p,l] of P){
 let q=new Map;
 for(let [mask,[s,paths]] of d)for(let j=0;j<N.length;j++)
   if(!(mask>>j&1)&&N[j][1]>=l){
    const M=mask|1<<j,t=s+Math.abs(p-N[j][0]),o=q.get(M);
    if(!o||o[0]>t)q.set(M,[t,paths.map(p=>[...p,j])]);
    else if(o[0]===t)o[1].push(...paths.map(p=>[...p,j]));
   }
 d=q;
}
const s=Math.min(...[...d.values()].map(v=>v[0]));
const sols=[...d.values()].filter(v=>v[0]===s).flatMap(v=>v[1]);
if(s+3!==267128||sols.length!==8||
   sols.some(a=>Math.max(...a.map((j,i)=>Math.abs(P[i][0]-N[j][0])))!==74972))
 throw Error('optima');
```

The scope is geometric tie structure within one deadline-optimal schedule, not arbitrary cut banks.
