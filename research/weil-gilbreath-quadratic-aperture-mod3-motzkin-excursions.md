# The Gilbreath aperture wheel has a weighted Motzkin return law

The [prime-skip two-rail construction](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md) has state (q,a), with move d=±1 taking a to a+d>0 and q to q+2(a+d). Its prime-labelled branch set from (37,4) is finite. Keeping only the necessary condition that every new term is nonzero mod 3 gives a different object: a genuinely infinite walk with an exact generating function, not evidence of an infinite prime-labelled rail.

Use the four residue states B=(1,1), F=(2,2), A=(1,0), D=(2,0) in (q mod 3,a mod 3). They contain the entire mod-3 orbit from (37,4). The paths between B visits are exactly:

| Word | Length | Change of level h=(a−1)/3 |
|---|---:|---:|
| +− | 2 | 0 |
| −−++ | 4 | 0, only at positive level |
| +++ | 3 | +1 |
| −−− | 3 | −1, only at positive level |

Indeed B→F can be a + step or the two − steps through A; F→B can be a − step or the two + steps through D. The lower boundary removes the two moves with an intermediate amplitude below 1. The actual integer label q is still carried by the original recurrence. At this sieve stage we count words, not terminal labels or prime branches.

Let z mark physical steps, and E count excursions returning to the same positive level without ever falling below it. First-return decomposition gives

    E = 1/(1−z²−z⁴−z⁶E).
    F0 = 1/(1−z²−z⁶E).
    F1 = 1/(1−z²−z⁴−z⁶E−z⁶/(1−z²)).

Here F0 counts loops at the boundary, and F1 counts returns to amplitude 4 from (37,4), with q merely returning to residue 1. For F1 a downward irreducible excursion has only the length-two horizontal move available at level zero, before its final ascent. The initial even coefficients of F1 are 1,1,2,5,11,25,58,135. The distinction between a boundary return and a bulk return is essential.

The positive radius is (sqrt(5)−1)/2: the bulk discriminant vanishes first at 1−z²−z⁴=2z³, equivalently z+z²=1. The quadratic solution is analytic inside that disc: there the series can be bounded by its real nonnegative majorant at any larger radius below the positive root, using the excursion recursion. At the positive root the discriminant has a simple zero. Both F0 and F1 have positive denominators there and retain its square-root singularity. Thus the limsup exponential growth per physical step is the golden ratio, even for words required to return to the same amplitude. The sieve count cannot establish any positive prime survival rate.

This is a local-to-global read on genuinely marked states: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) supplies the amplitude mark; [prime-gap admissibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) distinguishes a wheel-admissible word from primes; [local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) supplies the return decomposition. The two possible legs of lengths 1 and 2 at each residue switch give the golden-ratio polynomial; the height boundary converts their combined steps into weighted Motzkin excursions. None of this changes the consecutive-prime wall.

Finite check independent of the generating function:
```js
function counts(q,a,N){
 let M=new Map([[q%3+","+a,1n]]),S=[];
 for(let i=0;i<=N;i++){
  if(i%2===0)S.push(Number(M.get("1,"+a)??0n));
  let next=new Map();
  for(const [s,v] of M){
   const [r,b]=s.split(",").map(Number);
   for(const c of [b-1,b+1])if(c>0){
    const t=(r+2*c)%3,key=t+","+c;
    if(t)next.set(key,(next.get(key)??0n)+v);
   }
  }
  M=next;
 }
 return S;
}
if(String(counts(1,1,14))!=="1,1,1,2,4,8,17,37"||
   String(counts(37,4,14))!=="1,1,2,5,11,25,58,135")throw Error("replay");
```
