# Exact prime-wheel frontiers for strict mixed cancellation at width eight

The [strict consecutive-prime scan](https://github.com/eliottcassidy2000/math/blob/6467d6efe52a1fdbb11a7dbb3bc1a23afdc4041c/research/gilbreath-mixed-cancellation-real-strict-prime-windows.md) realizes all three possible single ranks when mixed rank is zero. Ask the inverse question: among all strictly compared tapes that pass the prime wheel, how small can their peak and span be?

The exact nondominated pairs are below, in **half-gap units**. Parenthetical counts are oriented tapes, not equivalence classes under reflection.
```
single rank   (maximum, sum; count)
0             (9,35;4)
1             (9,41;4) (10,35;2) (12,33;4)
2             (10,41;2) (11,33;2) (12,31;2)
```
In actual gap units the rank-zero optimum is (18,70), while rank two reaches a strictly shorter span 62 at a larger peak 24. Thus restoring more independent single effects can make one physical objective cheaper without improving the other. The wheel test is exact local admissibility for nine endpoints: all full gaps are even, and only 3,5,7 could still be filled.

## Complete finite certificate

All three ranks have a witness with maximum ≤10 and sum ≤41. Therefore any nondominated tape is in the union {maximum ≤10} ∪ {sum ≤41}; every excluded tape is dominated in its own rank by its listed witness. Build each tape from the left, maintaining the last value at each difference level. A tie in an existing cone cannot be removed by extension. A filled residue set cannot shrink. These two monotone screens give a complete enumeration of just 674 feasible tapes within the union. At a leaf use the linked strict zero-mixed criterion; in particular this is not a test of the apex value alone. The frontier check below retains one witness and the exact multiplicity for each pair.

```js
const replay = ()=>{
const gaps=[],last=Array.from({length:9},()=>[]),sig=Array.from({length:8},()=>[]);
const out=Array.from({length:3},()=>new Map());let valid=0;
function dfs(k,sum,peak,m3,m5,m7){
if(k===8){
const a=sig;if(a[6][0]===a[6][1])return;
const l=a[6][0]*a[5][0],r=a[6][1]*a[5][2],z=[l*a[4][0],l*a[4][1],r*a[4][2],r*a[4][3]];
if(z[0]===z[1]||z[1]===z[2]||z[2]===z[3])return;
const rk=+(a[2][0]===a[2][1])+(a[2][4]===a[2][5]);valid++;
const key=peak+","+sum,obj=out[rk].get(key);
if(obj)obj[2]++;else out[rk].set(key,[peak,sum,1,gaps.slice()]);
return;
}
const limit=Math.max(peak<=10?10:0,41-sum-(7-k));
for(let x=1;x<=limit;x++){
 let t=sum+x,a=m3|(1<<(t%3)),b=m5|(1<<(t%5)),c=m7|(1<<(t%7));
 if(a===7||b===31||c===127)continue;
 let y=x;last[k][0]=x;let d=1;
 for(;d<=k;d++){
 const dif=y-last[k-1][d-1];if(!dif)break;
 sig[d][k-d]=Math.sign(dif);y=Math.abs(dif);last[k][d]=y;
 }
 if(d<=k)continue;
 gaps[k]=x;dfs(k+1,t,Math.max(peak,x),a,b,c);
}}
dfs(0,0,0,1,1,1);
return {valid,front:out.map(o=>{let min=Infinity;return Array.from(o.values()).sort((a,b)=>a[0]-b[0]||a[1]-b[1]).filter(e=>{if(e[1]>=min)return false;min=e[1];return true})})}
};
console.log(JSON.stringify(replay()));
```

## A literal prime occurrence at one frontier point

An odd prime sieve through 20,000,000 finds exactly one occurrence among all seven frontier pairs with the stated ranks: single rank 1, (10,35), at 7,551,979–7,552,049 with half-gaps (5,1,3,2,10,5,6,3). In actual gap units this is (20,70). None of the other six frontier pairs occurs through that cutoff. The check sieves all numbers through the bound, slides nine consecutive primes, and runs the same leaf rank test when the maximum and sum match a frontier pair. No conclusion is made about other starts or the prime wall anchored at 2.
