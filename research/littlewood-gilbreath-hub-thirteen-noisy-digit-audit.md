# Exact noisy digit budgets for the 13-return order audit

In the [271-word residual fiber](https://github.com/eliottcassidy2000/math/blob/fc38a55d74b298f8e3f8b72ec0047053f43c5d1c/research/gilbreath-hub-thirteen-six-minimal-banks-and-one-word-read.md), after passing primes 307 and 359, certify the one named target. Each query reads one of the 65 physical mixed-radix digits, no rereads. All non-target words must be rejected. The exact worst-case budgets are:

| Errors allowed | Fixed digits | Adaptive digits |
|---|---:|---:|
| None | 2 | 2 |
| One flagged erasure | 4 | 3 |
| One arbitrary wrong reply | 6 | 5 |

These are verification budgets for this specified target, not reconstruction of an arbitrary order. Perfectly reliable prime tests are assumed.

## Lower bounds from two disjoint rivals

Use zero-based addresses and word IDs. Two rivals are
```
72,6,29,86,48,103,15,75,72,87,84,32,0
15,6,103,0,48,84,29,75,86,87,72,32,72
```
Their digit discrepancies from the target are, respectively,
```
{16,19,41,44}
{0,1,3,10,12,13,14,15,26,27,29,31,34,51,60}.
```
The sets are disjoint. A fixed erasure-safe bank must hit each at least twice; a fixed wrong-reply-safe bank must hit each at least three times, because Hamming balls of radius one intersect at distance two. This gives 4 and 6. The corresponding valid banks are (10,12,16,19) and (10,12,13,16,19,41); verify their discrepancy counts against all 270 rivals.

For adaptive erasure, an erasure on the first query would leave one successful digit with a budget of two; no single clean digit suffices. Three work: ask 15 then 16, with 19 as replacement if 16 is erased. If 15 is erased, use the clean pair (10,16).

For adaptive one wrong reply, the completely truthful path on the target has to hit both disjoint supports at least twice. Otherwise a rival could follow that same path with at most one lie. With just four reads, its last query must be the second hit of one rival. Change only the last reply on that path to the rival value. The resulting transcript can come either from the target with one lie or from the rival with its only lie at the earlier hit. The paths coincide until the final answer, and no fifth read is available. This proves the lower bound 5.

## Five-read verifier

The following tree gives the upper bound. In each node `[address,targetDigit,...branches]` the branches are `[actualReportedDigit,subtree]`; a missing branch rejects and "-" accepts. Exhaustive replay checked 1,367 terminating paths over the 271 words and every legal placement of one wrong report, even allowing a report of 2 on a binary digit.

```js
const tree=[10,0,[0,[12,0,[0,[16,0,[0,[19,0,[0,"-"],[1,"-"],[2,[41,1,[1,"-"]]]]],[1,[19,0,[0,[41,1,[1,"-"]]]]],[2,[19,0,[0,"-"]]]]],[1,[13,1,[1,[16,0,[0,"-"]]]]],[2,[16,0,[0,"-"]]]]],[1,[12,0,[0,[16,0,[0,"-"]]]]],[2,[12,0,[0,[13,1,[1,[16,0,[0,"-"]]]]]]]];
const d=n=>[36,12,6,3,1].map((x,i)=>Math.floor(n/x)%[3,3,2,2,3][i]);
// w is the target; rivals is the 270 rows defined in the linked fiber replay.
const t=w.flatMap(d), rows=rivals.map(w=>w.flatMap(d));
const hits=(x,I)=>I.reduce((s,i)=>s+(x[i]!==t[i]),0);
for(const x of rows){
 if(hits(x,[10,12,16,19])<2||hits(x,[10,12,13,16,19,41])<3)throw Error('fixed noisy bank');
 for(const P of [[15,16],[15,19],[10,16]])if(!hits(x,P))throw Error('adaptive erasure bank');
}
let terminal=0;
function audit(x,node,lies,steps,ok){
 if(node==='-'){if(!ok)throw Error('accepted rival');terminal++;return;}
 if(steps===5)throw Error('budget');
 const [i,a,...children]=node;
 for(let r=0;r<3;r++){const k=lies+Number(r!==x[i]);if(k>1)continue;
  const b=children.find(c=>c[0]===r);
  if(!b){if(ok)throw Error('rejected target');terminal++;}
  else audit(x,b[1],k,steps+1,ok);
 }
}
audit(t,tree,0,0,true);for(const x of rows)audit(x,tree,0,0,false);
if(terminal!==1367)throw Error('replay count');
```

The two disjoint rivals explain why a third-prime replacement that costs only two clean physical reads is substantially more expensive when those readings can fail. This is a result for one fixed multiset and wheel fiber, not actual prime runs.
