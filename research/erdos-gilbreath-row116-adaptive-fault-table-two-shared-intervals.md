# The row-116 seam under simultaneous silent errors and erasures

In the first 262,144 half-gaps, use the standard bands, parities and linked 47-wheel. Certify the actual integer row at depth 116 or 117, with no repeated physical interval. An announced erasure consumes an attempt; a silent error can report anything. Even exact sums cannot improve the table below. A bit per subtotal suffices.

| Silent errors | 0 erasures | 1 erasure | 2 erasures | 3 erasures | 4 erasures | 5 erasures |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 2 | 4 | 5 | 6 | 7 |
| 1 | 4 | 6 | 7 | 8 | 9 | 10 |
| 2 | 8 | 9 | 10 | 11 | 12 | 13 |
| 3 | 11 | 12 | 13 | 14 | 15 | 16 |
| 4 | 14 | 15 | 16 | 17 | 18 | 19 |

For example one wrong report costs four distinct attempts; one wrong and one erased costs six, not five. If physical repeats were allowed, reusing either clean joint certificate would take only three and four respectively.

## Lower and upper games

[Parmenides's arithmetic seam](https://github.com/eliottcassidy2000/abstract-structures/blob/1a756f57fce0b9796d84d479a3363e4ac787d3f8/abstract-concepts/gilbreath-wheel47-sharp-one-erasure-interval-staircase.md) has two actual bad witness tapes. One changes the two positive cuts P=149686 and Q=149687 by the same amount; the other changes the negative cut R=224659 in the opposite direction. All other cuts are fixed on these witnesses. On these two tapes plus actual, an exact interval can distinguish actual from neither, one, or both witnesses. The only two physical queries detecting both are PR and QR, and each produces the **same** changed subtotal on either witness (the positive sites are left of the negative one). Each separate witness check, even with exact subtotals, is binary on these three tapes. Grant unlimited separate witness checks to strengthen the lower-bound observer.

For the upper bound the signed displacements at P and Q are 0 or +2, at R 0 or -2. A bad row requires either R moved or both P and Q moved, by the per-group cut ledger. In the enlarged eight-vector model, these are the only vectors we must reject. Every observed cross check shows whether at least one of its endpoints moved. Individual checks to a fixed anchor show whether the one signed cut moved. Use fresh anchors for separate checks; nineteen are enough throughout the table. The first nineteen singleton wheel layers already occur at cuts
```
0 1 2 3 4 5 6 7 8 9 11 12 13 14 15 16 18 19 21
```
as verified by propagating candidates from prime 3 using actual bands and the 47-wheel. Since a forward layer already has a unique value, this introduces no future data or exact gap read. It is safe to use the same anchor with a *different* signed cut, but not necessary.

At depths 118 through 127 the positive family is gone, so the budget in this same range is 2t+e+1, by one singleton witness and repeated tests of different intervals from the remaining signed cut to these fixed anchors. Depth 128 needs zero. The seam is solely about finite certification, not proving adjacency or infinite Gilbreath.

## Exact decision replay

The state is a mask per number of spent lies, the consumed joint checks, and remaining budgets. Constant queries may be simulated truthfully and omitted; for the exact lower bound a report outside the two truthful labels eliminates all zero-new-lie states, which is dominated by either of the two included report branches. Select the first winning action in the upper recurrence to compile its adaptive policy.
```js
function late(H,t,e,upper){
 const L=upper?[0,1,2,3,4,5,6,7]:[0,1,4], bad=upper?240|8:6;
 const tests=upper?[[0,2],[1,2],[0],[1],[2]]:[[0,2],[0],[2]];
 const cols=tests.map(x=>L.reduce((m,b,j)=>x.some(i=>b>>i&1)?m|(1<<j):m,0));
 let M=new Map();
 function f(V,q,h,e){
  const u=V.reduce((a,b)=>a|b,0);if(!(u&1)||!(u&bad))return true;if(!h)return false;
  const k=[...V,q,h,e].join();if(M.has(k))return M.get(k);
  const b=cols.some((x,i)=>{
   const shared=upper?i<2:i===0;
   if(shared&&(upper?(q>>i&1):q>=2))return false;
   const N=shared?(upper?q|1<<i:q+1):q;
   return (!e||f(V,N,h-1,e-1))&&[x,~x].every(a=>f(V.map((m,i)=>(m&a)|(i?V[i-1]&~a:0)),N,h-1,e));
  });M.set(k,b);return b;
 }
 return f([(1<<L.length)-1,...Array(t).fill(0)],0,H,e);
}
const expected=[[1,2,4,5,6,7],[4,6,7,8,9,10],[8,9,10,11,12,13],[11,12,13,14,15,16],[14,15,16,17,18,19]];
for(let t=0;t<=4;t++)for(let e=0;e<=5;e++){
 const k=expected[t][e];
 if(late(k-1,t,e,false)||!late(k,t,e,true))throw Error(JSON.stringify([t,e,k]));
}
```
