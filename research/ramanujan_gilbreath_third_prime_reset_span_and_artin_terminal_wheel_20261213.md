# The third admissible fastest Gilbreath reset, and the Artin terminal wheel

**Proved:** the next admissible raw span after the known first two, at every dyadic cap, with all minimizing packets. An exact wheel test holds for every single-terminal variation. **Finite-exact:** actual consecutive-prime examples at caps 8,16,32. Neither conditional recurring local packets nor verified examples place a reset at the fixed prime wall.

Let Q=2^k, let b be a row of k positive half-gaps, and require its wall driver to reset 0,…,Q in k ticks to one height per parity. Use [Hardy's forced valuations and first two spans](hardy_gilbreath_shortest_reset_prime_span_20261213.md), equivalently the unique fastest driver (Q/2,Q/4,…,1). The forced half-gap weights are positive odd multiples of those heights. Use C=2Q, and write e for excess half-span over Q−1.

## Exact terminal wheel

Keep every entry but the last half-gap at its minimum. Write that last value as z. The allowed integers are exactly z=1,3,…,2k−1. Indeed the unchanged neighboring right edge in the descending prefix is constantly 2 at all its depths. Consequently the last apex is the (k−1)-fold iterate of x↦|x−2| at z. It is 1 exactly on the stated set: positive odds above 1 decrease by 2, and 1 is fixed.

The fixed raw offsets, relative to C, are −2^j for j=2,…,k+1. The last offset relative to C is 2(z−2). For an odd prime p, if p does not divide z−2 then 0 is absent from the relative offsets. If p divides z−2, the fixed offsets fill every nonzero class exactly when 2 generates the units and p−1≤k. Therefore admissibility is exactly
```
gcd(|z−2|, product of odd p≤k+1 with ord_p(2)=p−1)=1.
```
All raw offsets are even, so 2 does not veto. This is the same type of primitive-root price as in the [older append staircase](ramanujan_gilbreath_append_staircase_artin_and_common_wheel_price_20261213.md), but for a driver whose integer reset time is fixed, rather than for a family selected by apex bands.

## First admissible spans, minimizers and obstructions

For k≥2 the first two spans are C−2 and C+2 (excesses e=0,2). At k=2 these are the only possible packets. For k=3 or 4 the third span is C+10 (e=6), uniquely with suffix (4,6,3) in half-gap units. For every k≥5 the third span is **C+14** (e=8), with exactly two suffixes **(4,2,9)** and **(4,6,5)**.

For k≥5 the whole table through e=8 is as follows; all unspecified earlier entries remain dyadic. A dash denotes no wheel veto.
 
| e | Final three half-gaps | Small wheel veto |
|---:|---|---|
| 0 | 4,2,1 | – |
| 2 | 4,2,3 | – |
| 4 | 4,2,5 | 3 |
| 4 | 4,6,1 | 3 |
| 6 | 4,2,7 | 5 |
| 6 | 4,6,3 | 5 |
| 8 | 4,2,9 | – |
| 8 | 4,6,5 | – |
| 8 | 4,10,1 | 3 |
| 8 | 12,2,1 | 3 |

Completeness: increments must be multiples 2,4,8 on the last three sites, and the next position requires at least 16. The resulting short list is exactly the table. For the validity check, (4,6,z) differs from the dyadic prefix only at its final position after one cut, where the candidate is |6−z|. The suffix (4,10,1) becomes a single terminal 3 after two cuts; (12,2,1) becomes the preceding variant after one cut. All other rows follow from the last-entry fold. The first row height b_0 must equal Q/2, so for k=3 the third-to-last entry cannot change; for k=4 its change to 12 cannot give the required driver's next tick. Likewise remove any last-only fold with z>2k−1, and check (4,6,z) after one cut as above. These rules leave no smaller admissible exceptions.

Wheel check: the fixed offsets through the start of the affected suffix, relative to C, are the negative powers from −2^4 through −2^(k+1) (including the initial zero offset before translation). Append −8,−4,2(z−2) for a one-edit terminal and −8,+4,2z+4 for suffix (4,6,z). For (4,10,1) the suffix offsets are −8,+12,+14; for (12,2,1) they are +8,+12,+14. Thus 3 covers the four rows labeled 3. In (4,2,7), add the final +10 to complete the 5-wheel as soon as k≥4. In (4,6,3), p=5 is the only possible veto because +10 is the only new offset with an odd prime divisor, and full coverage only begins at k=5. In the two admissible e=8 rows only p=7 can see the formerly missing origin; the negative powers modulo 7 lie in {3,5,6}, so even the additional +4 cannot cover the wheel. These statements concern admissibility. As with other fixed admissible prime patterns, forcing arbitrary recurrences with no intervening primes would additionally need a prime-tuples theorem (CRT can mark the intervening composites conditionally).

## Actual consecutive examples

- Q=8, raw gaps (8,12,6): primes 1523,1531,1543,1549 (span 26).
- Q=16, raw gaps (16,8,12,6): primes 19777,19793,19801,19813,19819 (span 42).
- Q=32, raw gaps (32,16,8,4,18): primes 11649731,11649763,11649779,11649787,11649791,11649809 (span 78), identified by [the parallel wider sieve](https://github.com/eliottcassidy2000/math/commit/1f14e05ad1058bea424d060689e4cf0ffd379481) and checked here by trial division at every integer in the interval.
- Q=32, raw gaps (32,16,8,12,10): primes 3583871,3583903,3583919,3583927,3583939,3583949 (span 78). The (4,18) witness lies outside the 10-million census below. No third-span occurrence at caps 64 through 512 was found in that census.

Independent precedent for using the same residue to avoid all odd primes: [Hardy's two prime spans](hardy_gilbreath_shortest_reset_prime_span_20261213.md). Contrast with the [uniform-driver clock](gilbreath_uniform_driver_reset_limit_and_sharp_tail_20261213.md): admissibility prices where a specific fast packet can occur; it does not predict a random driver time or a transport probability.

## Replay

```js
function wall(a){let w=[];while(a.length){w.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]))}return w.join(",")}
function veto(a){
 const c=[0];for(const x of a)c.push(c.at(-1)+2*x);
 for(let p=3;p<=c.length;p+=2){
  let ok=true;for(let q=2;q*q<=p;q++)if(p%q===0)ok=false;
  if(ok&&new Set(c.map(x=>x%p)).size===p)return p;
 }
 return 0;
}
for(let k=2;k<=16;k++){
 const b=Array.from({length:k},(_,i)=>2**(k-1-i)),w=b.join(","),result=[];
 function rec(i,left,a){
   if(i===k){if(wall(a)===w&&!veto(a))result.push(8-left);return;}
   for(let j=0;2*j*b[i]<=left;j++)rec(i+1,left-2*j*b[i],[...a,(2*j+1)*b[i]]);
 }
 rec(0,8,[]);
 const lists=k===2?[0,2]:k===3?[0,2,6,8]:k===4?[0,2,6,8]:[0,2,8,8];
 if(result.sort((a,b)=>a-b).join(",")!==lists.join(","))throw Error("admissibility");
}
const N=10000000,B=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!B[i])for(let j=i*i;j<=N;j+=i)B[j]=1;
for(let i=2;i<=N;i++)if(!B[i])P.push(i);
for(let k=3;k<=9;k++){
 const b=Array.from({length:k},(_,i)=>2**(k-1-i));
 for(const t of k<=4?[[6,3]]:[[2,9],[6,5]]){
  const g=[...b.slice(0,-2),...t].map(x=>2*x);
  let hit=null;
  for(let j=0;j+k<P.length;j++)if(g.every((x,i)=>P[j+i+1]-P[j+i]===x)){hit=P.slice(j,j+k+1);break}
  console.log(k,g,hit);
 }
}
```
