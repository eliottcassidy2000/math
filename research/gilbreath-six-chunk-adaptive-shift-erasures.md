# Adaptive loss of a whole shift in the six-chunk profile

A [prime-label erasure](https://github.com/eliottcassidy2000/math/blob/14fdb45cacea3a96919e7f3f07461f9e10c9e89a/research/gilbreath-six-chunk-adaptive-erasure-banks.md) removes one prime across all shifts. Here the erased report is instead **one entire named shift**. An intact shift supplies every proper prime-divisor flag up to the chosen ceiling. A bank must veto all 62 original wheel survivors; shifts may not be read twice. The unbounded-prime case uses the exact finite list of all useful prime factors, not an assumption about larger primes.

| Prime ceiling | Fixed shifts, 0/1/2/3 erasures | Adaptive shifts, 0/1/2/3 erasures |
|---|---|---|
|31|6,10,–,–|6,8,–,–|
|73|4,8,10,–|4,6,7,–|
|149|4,6,9,12|4,5,7,8|
|5209|2,4,6,8|2,4,5,6|
|Uncapped|2,4,5,6|2,3,4,5|

A dash means even reading all 16 available shifts cannot tolerate the specified losses. At ceiling 149 the three-erasure worst case drops from twelve shifts to eight with feedback. Without a ceiling the adaptive values attain the clean minimum plus the number of erasures: an adversary can erase the first e reads without revealing anything, and at least two more intact shifts are necessary.

## Exact recursion and replay

On a transcript of negative or erased reports, write s for the word mask already vetoed, t for the consumed shift names and e for the remaining erasures. For any next shift i, the negative branch moves to s∪M_i, while the erased branch leaves s alone and spends an erasure. A positive report halts. The worst-case value is the minimum over i of one plus the maximum of the applicable child values. A query with no gain can be skipped: a strategy is still safe if it assumes the vacuous report was intact and ignores that shift thereafter. The state graph is finite and decreasing in the number of available shifts.

Generate E, H, maps, FULL and pop from the [factor-bank replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md), up to function solve.
```js
function shiftBudgets(cap){
 const ps=[...maps[0].keys()].filter(p=>p<=cap);
 const M=H.map(h=>E.reduce((z,n,i)=>ps.some(p=>n+h>p&&(n+h)%p===0)?z|(1n<<BigInt(i)):z,0n));
 const memo=new Map(), S=H.length;
 function f(s,t,e){
  if(s===FULL)return 0;
  const k=s+':'+t+':'+e;
  if(memo.has(k))return memo.get(k);
  let v=99;
  for(let i=0;i<S;i++)if(!(t>>i&1)&&(M[i]&~s)){
   const u=t|(1<<i),a=f(s|M[i],u,e);
   if(a>=v)continue;
   const b=e?f(s,u,e-1):0;
   v=Math.min(v,1+Math.max(a,b));
  }
  memo.set(k,v);return v;
 }
 const st=[99,99,99,99];
 for(let z=1;z<1<<S;z++){
  const V=[0n,0n,0n,0n];
  for(let i=0;i<S;i++)if(z>>i&1){
   for(let j=3;j>=1;j--)V[j]|=V[j-1]&M[i];V[0]|=M[i];
  }
  const n=pop(BigInt(z));
  for(let j=0;j<4;j++)if(V[j]===FULL)st[j]=Math.min(st[j],n);
 }
 return [st,[0,1,2,3].map(e=>f(0n,0,e))];
}
const out=[31,73,149,5209,Infinity].map(shiftBudgets);
if(JSON.stringify(out)!=='[[[6,10,99,99],[6,8,99,99]],[[4,8,10,99],[4,6,7,99]],[[4,6,9,12],[4,5,7,8]],[[2,4,6,8],[2,4,5,6]],[[2,4,5,6],[2,3,4,5]]]')throw Error('replay');
```
All claims are on this finite profile, not the leading Gilbreath column.
