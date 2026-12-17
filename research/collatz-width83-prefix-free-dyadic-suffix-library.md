# Decode the dyadic guard into a prefix-free suffix library

This answers the memoization question from [Euclid's sharp two-prime prefix check](https://github.com/eliottcassidy2000/math/blob/8103fb80f6d8f1e75625f3f460f1568c363f8d57/research/collatz-fixed-ascent-83-shortest-two-prime-prefix-vetoes.md). For landing 4, let the incoming carry/odd-count be c,h and the remaining suffix length/odd-count be s,j. The [linked scanner](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) checks whether u or u+δ is square mod 2^20 for u=c_final / 3^(h+j)−7, δ=27·2^17. The quotient here uses a unit inverse.

Starting from y=0, use y↦2y on even suffix moves and y↦(2y−1)/3 on odd suffix moves. Then
`u = 2^s c / 3^(h+j) + y − 7.`
For s≤20 the incoming prefix vanishes from the mod-2^s reading. Furthermore the suffix map to y mod 2^s is **bijective across all words**, not just within an odd-count class: the last move equals y mod 2, and the previous residue mod 2^(s−1) is y/2 or (3y+1)/2 accordingly. Repeating recovers the entire word and its j. Thus generate admissible projected square residues first, then decode, instead of generating every suffix and testing afterward. This costs no re-read of its odd pattern. Store each surviving word with its j and the integer relative carry T=−3^j y, so the same word transports to both late primes; do not intersect independent counts.

At s=20, the library has **174,768** words out of 1,048,576. In bucket j=10 it has **28,066** out of 184,756. At five unread moves the six counts by final extra odds are (1,2,1,2,1,0). For s≤17 the two shifts coincide modulo 2^s, giving an exact total over j of (2^s+8)/6 for even s or (2^s+10)/6 for odd s, via the usual count of nonzero even valuations and residue 1 mod 8 when at least three unit bits are visible. For s≥20 one can always use the library on just the last 20 moves of the suffix. For s<20, saved low-bit legality is only necessary: apply the remaining high bits using the incoming carry and retain the existing linked phase gate. At s=20 the dyadic guard is exact outright. The two known h=54 branches still have sharp depth 78 under the combined local prefilter; the library changes which words have to be generated, not that cutoff or the global inverse bound.

```js
function library(s){
 const m=1<<s, mask=m-1, delta=(27<<17)&mask, square=[0];
 for(let k=0;2*k<s;k++){
   const b=1<<(s-2*k), step=Math.min(8,b);
   for(let u=1;u<b;u+=step)square.push(u<<(2*k));
 }
 const allowed=new Set(square.flatMap(r=>[r,(r-delta)&mask]));
 function decode(y){
   let word='',j=0;
   for(let i=s;i>0;i--){
     const b=y&1;j+=b;word=String(b)+word;
     y=(b?(3*y+1)>>1:y>>1)&((1<<(i-1))-1);
   }
   return {word,j};
 }
 const counts=Array(s+1).fill(0);
 for(const r of allowed)counts[decode((r+7)&mask).j]++;
 return counts;
}
const d=library(20);
if(d[10]!==28066||d.reduce((u,v)=>u+v,0)!==174768||library(5).join()!=='1,2,1,2,1,0')throw Error('suffix census');

```
