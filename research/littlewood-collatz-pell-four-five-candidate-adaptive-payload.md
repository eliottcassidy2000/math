# Adaptive Pell payloads with four and five surviving digits

Extend the [three-candidate majority budget](https://github.com/eliottcassidy2000/math/blob/38409574e62847ccd59d86eb00139b67d992230a/research/collatz-pell-triangle-adaptive-bit-budget-majority.md). The final raw observer is injective on the marked cell, so it may answer any bit predicate of the surviving candidates. Give the candidates arbitrary nonnegative remaining lie allowances; write \(S\) for the sum of the largest three. With \(s\) flagged bit erasures the exact adaptive worst-case counts are:

| Candidates | Adaptive bit budget |
|---|---:|
| Four | \(S+s+2\) |
| Five, allowances not all equal | \(S+s+2\) |
| Five, allowances all equal to \(t\) | \(3t+s+3\) |

For four candidates the exact **fixed** budget is \(S+\lceil3(s+1)/2\rceil\). Thus a fourth candidate costs nothing over the largest triangle, even with unequal allowance, but a fifth costs exactly one more when they all tie. These are final payload costs, not counts of the preceding full raw reports.

## Adaptive proof

Spend all erasures first for the lower bound. Restricting to the three largest allowances gives \(S+2\) by the triangle theorem. With five tied candidates, one answer to the first binary question keeps at least three tied candidates uncharged, adding a forced extra question.

For the upper bound, use induction on candidate budgets, with the known two- and three-candidate games as base cases. At four, ask a two-versus-two question. In either answer, every triple still present contains a decremented candidate (there are only two uncharged ones). Thus its new sum is at most \(S-1\), and the maximum triple sum drops by at least one. If only two survive, their new combined allowance is at most \(S\), so their two-candidate cost is at most \(S+1\).

At five with unequal allowances, choose a two-versus-three split such that the three-side sum is strictly smaller than \(S\). This is always possible: put a strictly larger candidate on the two-side and a strictly smaller one on the three-side. The split can also be chosen so neither answer makes all five allowances equal. Equality in a child would require the parent to have exactly two or three higher allowances, all exactly one above the rest, and for those candidates to be precisely the decremented side. In that case put a higher candidate on each side, still keeping a higher candidate on the two-side and a lower one on the three-side. This simultaneously prevents equality and keeps the three-side sum below \(S\).

Now any surviving triple either includes a decremented candidate, or is the three-side unchanged and has sum below \(S\). Thus we again have a drop of at least one; a five-candidate child is still unequal, and the induction applies. If five start tied, ask any two-versus-three question first. When \(t>0\), both children have unequal allowances, with \(S'\le3t\); when \(t=0\) the clean three-bit binary tree suffices. An erased question never changes state, so a fresh physical predicate with the same answers on surviving candidates implements the same logical question and adds at most one per erasure.

## Fixed four-candidate construction

On the three largest candidates the triangle lower bound is \(S+\lceil3(s+1)/2\rceil\). Write the sorted allowances as \(a\le b\le c\le d\). Repeat the three balanced pair partitions of the four names \(a\) times; this separates every pair \(2a\) times. Add singleton columns with multiplicities \(0,b-a,c-a,d-a\). Together these supply the sum of the two allowances on every pair, using \(S\) columns. Finally use \(\lfloor(s+1)/2\rfloor\) full blocks of the three balanced partitions, and if \(s+1\) is odd add two different partitions. These supply at least \(s+1\) extra distances at cost \(\lceil3(s+1)/2\rceil\).

## Actual reflected-report instances

On a fixed branch of the length-32 Pell family, a [shifted folded reader](https://github.com/eliottcassidy2000/math/blob/3745925df38dda58368eeb117252f09bcaa0bd6f/research/collatz-pell-folded-relay-all-precision-two-shift-fault-budget.md) can implement any reflection center on the odd target ring. Take the four cycle vertices \(0,1,3,7\) or the five cycle vertices \(0,1,3,7,15\). For each cycle edge choose the distinct center equal to its endpoint sum, and report that edge's common raw address. Each candidate vertex agrees with two full reports; with respectively two or three whole-report faults all four or all five can be the truth. Conversely, every candidate needs at least two compatible reports, and each report has at most two candidates, so the corresponding first stage can never leave more than four or five. The final packet lies are charged separately. All these exponent phases occur on the same marked Pell family; a single seed need not realize different answers at once.

### Small exact replay

```js
const cache=new Map();
function F(V){
 const A=V.filter(x=>x>=0).sort((a,b)=>a-b), n=A.length;
 if(n<2)return 0;
 const k=A.join();if(cache.has(k))return cache.get(k);
 let best=Infinity;
 for(let m=1;m<1<<(n-1);m++){
   const x=A.map((a,i)=>a-(m>>i&1)),y=A.map((a,i)=>a-1+(m>>i&1));
   best=Math.min(best,1+Math.max(F(x),F(y)));
 }
 cache.set(k,best);return best;
}
let n=0;
function check(A,len,b){
 if(A.length===len){
  const S=A.slice(-3).reduce((x,y)=>x+y,0);
  if(F(A)!==S+2+(len===5&&A[0]===A[4]?1:0))throw Error(A);
  n++;return;
 }
 for(let j=b;j<=6;j++)check([...A,j],len,j);
}
check([],4,0);check([],5,0);
if(n!==672)throw Error(n);
```
