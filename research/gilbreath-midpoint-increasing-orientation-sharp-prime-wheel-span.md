# The increasing midpoint chamber first passes the prime wheel at span 654

The two strict midpoint chambers obtained by reversing *every* prescribed comparison give equivalent frozen coefficient-response ranks. Reversing every sign multiplies each full path ledger by the common factor (−1)^(P−1), including when comparing two edited references. But on positive integer tapes the admissible span depends on orientation.

Take width 8. Require right parent > left parent at every comparison except the first forming row 4, where left parent > right parent. The [unconstrained shortest tape](https://github.com/eliottcassidy2000/math/blob/83b197935744026546dd4cc2025d0af15656abf5/research/gilbreath-midpoint-positive-gap-lift-and-affine-prime-template.md) has half-span 255, or span 510, and is not locally admissible. **The shortest locally admissible tape in this orientation has prime-unit span 654**, attained uniquely by half-gaps
```
3, 4, 6, 12, 23, 43, 81, 155
```
with offsets 0, 6, 14, 26, 50, 96, 182, 344, 654. This compares with span **642** for the [opposite chamber](https://github.com/eliottcassidy2000/abstract-structures/blob/85ffa132aaa54ce7f06ebc2296afd24dcede03c6/abstract-concepts/gilbreath-midpoint-sign-sharp-span-and-prime-admissibility.md). In particular the ranking by unconstrained span (510 against 584) reverses after local prime admissibility (654 against 642). This does not follow by reflecting the increasing tape: reflection also moves the marked comparison to the other boundary.

## Exhaustive bounded certificate

Let t_r be the first entry of row r, except define t_3 to be the *second* entry of row 3. Then every strict positive tape in this chamber has a unique t in the positive integer orthant: reconstruct by signed prefix summation with initial entry t_r, except at row 3 where the initial entry is t_3 plus the first entry of row 4. This makes both entries at the reversal positive, and all other rows are increasing. Inverting the positive recursion gives a linear map of the eight t_r. At t=(1,…,1) the span in half-gap units is 255; its coefficients on the eight increments t_r−1 are (8,28,56,70,56,28,8,1). Thus every tape below or at the claimed cutoff comes from a nonnegative increment vector of that weighted sum at most 72.

There are exactly 2,338 vectors in that budget. Of these, 91 pass the mod-three wheel and one passes both mod three and mod five; the same tape passes mod seven. The offset set is even, and no prime above seven can have all its residue classes hit by nine offsets. The unique passing vector is t=(3,1,1,1,2,1,1,1).

```js
function tape(t) {
  let a=[t[7]];
  for(let r=6;r>=0;r--) {
    const b=[t[r]+(r===3?a[0]:0)];
    for(let i=0;i<a.length;i++) b.push(b[i]+(r===3&&i===0?-1:1)*a[i]);
    a=b;
  }
  return a;
}
const ones=Array(8).fill(1), sum=a=>a.reduce((x,y)=>x+y,0);
const base=sum(tape(ones));
const cost=ones.map((_,i)=>sum(tape(ones.map((x,j)=>x+Number(i===j))))-base);
let total=0, pass=[0,0,0], sols=[];
function visit(t,budget) {
  if(t.length===8) {
    total++;
    const a=tape(t), off=[0];
    for(const x of a) off.push(off.at(-1)+2*x);
    if([3,5,7].every((p,i)=>new Set(off.map(x=>x%p)).size<p && ++pass[i]))
      sols.push([t,a,off]);
    return;
  }
  const c=cost[t.length];
  for(let j=0;j*c<=budget;j++) visit([...t,1+j],budget-j*c);
}
visit([],327-base);
if(total!==2338 || String(pass)!=="91,1,1" || sols.length!==1
   || sols[0][2].at(-1)!==654) throw Error("certificate");
```

The [abstract bounds on marked lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md) suggest keeping the observation quotient, the integer realization, and the arithmetic wheel separate. Here even the order of two candidates changes in the passage from integer to locally admissible tapes. Neither orientation gives an actual packet of consecutive primes or a conclusion about the apex starting at 2.
