# Sharp adaptive readout of the six-toll Gilbreath certificate

[Weil's fixed readout](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md) gets 10 arbitrary XOR queries or 11 of width at most two to withstand one wrong answer. With feedback the exact counts are **8 if rereads are allowed, 9 if a physical XOR cannot be repeated**. Both upper bounds need width at most two. This uses the same inherited finite triangle and fault model, not a new condition on primes.

## Upper bounds as cycle and triangle checks

Subtract the expected answers: the actual tape is zero; a bad tape changes a compulsory bit or both alternative bits. Ignore one alternative and regard the remaining six bits and a trusted zero as seven vertices on a cycle. Read all seven edge XORs. On the first disagreement with the zero tape:

- With repeats, immediately reread that edge.
- Without repeats, immediately read a two-edge path between its endpoints through a vertex three steps ahead of its starting endpoint. Neither query is a cycle edge.

Reject on any second observed discrepancy, even if it comes from the added checks. Otherwise accept at the end. The true tape passes with one wrong reply. A bad tape makes a nontrivial cut of the cycle. If the first discrepancy was a lie on an actual zero edge, all subsequent replies are honest; any earlier true-disagreeing edge would have been observed, so a true disagreement is still ahead. If the first discrepancy was honest, it lies on the cut. The remaining cycle must cross at least once more; the verification edge or the two-edge path also crosses at least once. These additional disagreements are on separate queries, so a single lie cannot hide both.

## Matching lower bounds, even for arbitrary XORs

Restrict first to the six-dimensional subspace V on which the two alternative changes agree. Every nonzero point of V is bad. Follow the honest zero path and take the query where the restriction first acquires rank six. It cannot be before read six, and a nonzero point of V agrees with all preceding queries but not this one. On the branch that diverges here, the true zero tape has used its lie while this bad point has used none. The branch needs at least two more queries: with only one, the bad point can give the response expected from zero. Hence at least eight reads.

Suppose depth eight is possible without repeats. The honest zero path has at least seven reads, since the answer code on that path must distinguish the 64 points of V at distance at least two from zero. For its first seven queries the same distance condition holds against all bad points: a bad tape differing at most once can fake the seven honest replies, and either reply to the eighth query is consistent with zero and one lie. The restriction is therefore the even-weight code of length seven (it has dimension six, and the unique parity check must hit every singleton). The full seven-flag map cannot have rank seven: all seven unit response words would then have distinct nonzero preimages, and there are only two nonzero changes that are not bad. Thus the full map has rank six and its kernel is exactly one alternative coordinate.

Now give six honest zeros and one discrepancy at query seven. Zero with a single lie must be accepted. For each j from one to six, consider the lifts of the even response word with ones at j and seven. Every bad lift reaches the same branch by spending its lie at j, and must be rejected by query eight, hence must evaluate to one on it. The six response words are independent; at least one has both lifts bad, since the subspace supported on the alternatives alone is at most one-dimensional after taking the quotient. Consequently query eight vanishes on the kernel. On the quotient it takes value one on all six independent words, exactly as query seven does. It is the *same physical query*, a contradiction.

The same proof applies to m compulsory bits plus an either/or pair for m≥3: the worst-case counts with one wrong reply are m+3 and m+4, respectively. Relative to the [adaptive pivot](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) and [guarded cut](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-computation) approaches, the key distinction is that the lower bound fixes the physical XOR at the last fork, while the upper bound can exchange that repeated edge for a triangle without spending a third bit in any query.

## Exact replay

All 127 admissible target/bad assignments and 10 error positions (including no error), in each mode. Here `text` can be replaced by `console.log` in a standalone JS shell.

```js
const par=x=>{let b=0;while(x){b^=1;x&=x-1}return b};
const E=(i,j)=>(i===0?0:1<<(i-1))^(j===0?0:1<<(j-1));
function run(x,err,noRepeat){
 let cur=0,seen=0,bank=[];
 function read(q){if(noRepeat&&bank.includes(q))throw Error("repeated");bank.push(q);return par(x&q)^Number(cur++===err);}
 for(let i=0;i<7;i++){
   const j=(i+1)%7,q=E(i,j);
   if(!read(q))continue;
   if(seen++)return [false,cur];
   if(noRepeat){const w=(i+3)%7;if(read(E(i,w))||read(E(w,j)))return [false,cur];}
   else if(read(q))return [false,cur];
 }
 return [true,cur];
}
let summary=[];
for(const nr of [false,true]){
 let n=0,max=0;for(let x=0;x<128;x++){
   const bad=!!((x&31)||((x&96)===96));
   const target=(x&63)===0;
   if(!bad&&!target)continue;
   for(let r=-1;r<9;r++){
     const [ok,t]=run(x,r,nr);
     if(ok!==target)throw Error([x,r,nr,ok]);
     n++;max=Math.max(max,t);
   }
 }
 summary.push({nr,checked:n,max});
}
text(summary);
```
