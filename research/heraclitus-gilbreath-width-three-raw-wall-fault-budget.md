# Raw-cell faults versus comparison faults for the width-three wall

Extend [Parmenides's two alternative returns](https://github.com/eliottcassidy2000/abstract-structures/blob/83dc94c183e691b4ceb0dfdb73e57c7ad84caaa2/abstract-concepts/gilbreath-binary-wall-alternative-return-parity-and-noisy-budget.md), at triggers/lags (0,3) and (1,1). Only the public synthetic binary bulk with two distinct wall values is considered. A raw read observes one wall value at a new time, not the XOR of two values. A fault corrupts that cell's returned value. Raw reads do not test cooling of actual prime gaps.

Give the initial wall bit the name r. Use the source's bulk coordinates (a,b,c₀) in which the Boolean target is c₀=0 or (a,b)=(0,0). The source's time-zero comparisons have forms c₀,c₀+a,c₀+b according to time modulo three. Consequently the raw forms at times 1,2,… are exactly three, recurring at different physical times:

    r+x, r+y, r+z,       (x,y,z)=(c₀,c₀+a,c₀+b).

Time zero is the sole occurrence of r on its own. The target in (x,y,z) is ¬x OR (y AND z).

## Trusted initial wall bit

If r is known without charge or fault, all three raw forms are individually readable arbitrarily many times by picking distinct cells. Each variable is essential: choose y=z=0 to see x, x=z=1 to see y, and x=y=1 to see z. Hence a fixed bank that tolerates f wrong and e flagged erased raw reads must repeat *each* variable 2f+e+1 times. This is necessary by examining an essential neighboring pair for each variable (the relevant cross-distance is exactly its repetition count), and sufficient by decoding each variable. The exact fixed cost is 3(2f+e+1).

With feedback and no erasures the exact budgets for f=0,1,…,6 are

    3, 6, 9, 12, 15, 18, 21.

The computation below is an exhaustive minimax recursion on eight possible masks, rather than a search for a particular strategy. Its depth condition correctly retains every scenario explaining the transcript with at most f errors. Erasures add exactly e: ignore each and query a later distinct occurrence, and for the lower bound an adversary can erase the first e reads. No general adaptive formula beyond the displayed fault range is claimed. For one wrong raw read the answer is therefore *9 fixed or 6 adaptive*, instead of 6 fixed or 5 adaptive for wrong comparisons.

## Untrusted initial wall bit

Without faults, four raw cells are necessary and sufficient even adaptively (the same minimax code over the 16 possibilities checks this). With even one fault or one erasure at an allowed raw cell, deciding the alternative return becomes **impossible**. For example take a=1,b=0 and compare (r,c₀)=(0,0) with (1,1). Their classifications differ, but all raw values after time zero agree because the change in r cancels the change in c₀ on each recurrent phase. They differ at the single cell at time zero. An adversary can flip or erase just that cell, after which all possible adaptive transcripts can be identical. No quantity of later raw reads repairs it.

## Replay

The recursion stores one bitmask of hypotheses per exact spent-error count. On answer mask M it keeps the agreeing members at their present spent count, and moves disagreeing members from count i−1 to count i. A leaf is feasible exactly when all surviving states have the same classification, including the vacuous empty leaf. Repeated query forms use distinct times; the untrusted computation permits repeating time zero, but uses zero faults there, so a repeat adds no information and cannot improve the lower bound.

```js
function firstBudget(n,accept,queries,f,limit){
 const ALL=(1<<n)-1,init=[ALL,...Array(f).fill(0)],memo=new Map();
 function win(A,d){
  const U=A.reduce((a,b)=>a|b,0);
  if(!(U&accept)||!(U&(ALL^accept)))return true;
  if(!d)return false;
  const key=A.join(',')+';'+d;if(memo.has(key))return memo.get(key);
  const ok=queries.some(Q=>[Q,ALL^Q].every(M=>win(A.map((a,i)=>(a&M)|(i?A[i-1]&(ALL^M):0)),d-1)));
  memo.set(key,ok);return ok;
 }
 for(let d=0;d<=limit;d++)if(win(init,d))return d;
 return null;
}
const clean=[170,204,240],pass=213;
console.log(Array.from({length:7},(_,f)=>firstBudget(8,pass,clean,f,3*(2*f+1))));
let accept=0;const unk=[0,0,0,0];
for(let i=0;i<16;i++){
 const r=i&1,h0=i>>1&1,h1=i>>2&1,h2=i>>3&1;
 const [x,y,z]=[r^h0,r^h1,r^h2];
 if(!x||y&&z)accept|=1<<i;
 for(let j=0;j<4;j++)if(i>>j&1)unk[j]|=1<<i;
}
console.log(firstBudget(16,accept,unk,0,4));
```
