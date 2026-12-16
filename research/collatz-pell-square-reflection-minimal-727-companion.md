# A minimal companion resolves the 727 Pell-square ambiguity

For seeds of the fixed length-(32,32) Collatz pair on an exact rung at least seven, the Pell exponent is e≡0 or 5 modulo 8. Two **residue values**, v_e² modulo 181 and modulo 727, determine e modulo **364** on this domain. Prime **181 is the smallest prime companion** which, together with the 727 value, can do this even when the branch is already known. This reads numerical residues, not merely square/nonsquare flags. It is not a third-join exclusion.

## The reflection left by one read

Let S=1+√6, U=5+2√6 and S U^e=u_e+v_e√6. Over an odd residue field with p∤30, use the quadratic algebra R=F_p[√6], either a field or a split product. The norm of every S U^e is −5. Thus the value v_e² also fixes u_e². Any two elements with those same values differ by a global sign or by a sign followed by conjugation. This remains true if either coordinate is zero.

The positive period d_p of U up to sign divides p−1 or p+1 according as 6 splits or is nonsquare. Equality up to sign fixes e mod d_p because S is a unit. If there is a phase c_p with S U^c_p=±conjugate(S), conjugating S U^e maps e to c_p−e. Thus one value either gives one exponent class or a reflected pair. If that phase is absent the read is injective.

Here the exact clock data are
```
p       d_p    c_p
181      91     17
727     364    228
```
Modulo 727 the allowed addresses are 0 and 1 modulo 4, because d_727 is divisible by 4 but not 8. On the branch 1 the reflection maps 1 to 3, so the 727 value already determines the address. There are 46 distinct 727 values on the 91 addresses of branch 0; all 45 nontrivial pairs are reflected within that branch.

For a collision of both reads, let e'≡228−e mod 364. At 181 the reflected alternative would require 228≡17 mod 91, which is false. The unreflected alternative instead forces 2e≡228 mod 91, hence e≡23 mod 91. Of the four lifts modulo 364, the two fixed under the 727 reflection are 114 and 296; the only unequal pair is **23 and 205**. That pair has residues 3 and 1 modulo 4, so it cannot lie in the allowed domain. The argument gives the exact collision before taking the branch, rather than assuming either local sign remains valid after combining the reads.

## Why no earlier prime suffices

If a companion read has period d and 91∤d, let g=gcd(d,364). On branch 0, choose two distinct 727 reflected addresses that agree modulo g. To see they exist, modulo 4 the reflection fixes the entire branch. On the 91-factor the agreement condition is 2e≡228 mod gcd(g,91), leaving at least seven choices if that divisor is proper. Only one can be globally fixed within branch 0. The two distinct addresses can be extended by CRT to the **same** residue modulo d, and both extended to the same exact rung and the same shared integrality class of matching parity. Indeed the 727 odd factors 7 and 13 are coprime to the odd integrality modulus, while additional fixed congruences can be matched by choosing the two exponents to agree modulo the intersection with that combined modulus. For every odd p<181, the companion period divides p±1 in the unramified case, so it lacks the factor 91. At 2 the clock is 2-primary; at 3 the reduction has a unipotent 3-part and sign; at 5 the norm degenerates but the update has an order dividing p−1 since 6 is a nonzero square. These primes cannot recover the missing 727 address either.

This is the same kind of test as the [Moore rectangle veto](moore57-four-shore-carry-spectral-and-rectangle-veto.md): diagonal observations are allowed to collide, but their *common* underlying state cannot switch between the separate readouts. The known no-seam classes are retained; no table overlap is assumed.

## Exact replay

```js
function trace(p){
 const rows=[];let u=1,v=1,c=-1;
 do {
  if((u===1&&v===p-1)||(u===p-1&&v===1))c=rows.length;
  rows.push(v*v%p);
  [u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];
  if(rows.length>p+1)throw Error('period');
 }while(!((u===1&&v===1)||(u===p-1&&v===p-1)));
 return [rows,c];
}
const [A,a]=trace(181),[B,b]=trace(727);
if(A.length!==91||a!==17||B.length!==364||b!==228)throw Error('clock');
const hits=new Map,rep=[];
for(let e=0;e<364;e++){
 const x=A[e%91]+','+B[e];if(hits.has(x))rep.push([hits.get(x),e]);hits.set(x,e);
}
if(JSON.stringify(rep)!=='[[23,205]]')throw Error('collision');
for(const [branch,count] of [[0,46],[1,91]]){
 const q=new Set(B.filter((_,i)=>i%4===branch));if(q.size!==count)throw Error('branch');
}
```

## The two actual length-75 tapes

Apply the two square **flags** to the exact ternary, integrality and dyadic base classes of the [48-odd tape](https://github.com/eliottcassidy2000/math/blob/b0abb134152ce96237c17d9e1d5d8243ecb52f37/research/collatz-length75-candidate-shared-parity-veto-at-5-and-31.md) and the [49-odd tape](https://github.com/eliottcassidy2000/math/blob/07c9ac9f81b5b542b9e728e24c6289fb12d9e1ed/research/fermat-collatz-first-block-landing-five-through-75-and-7-31-landing-four.md). Both flags can be checked on one address modulo 364, with no seam restriction:

| Odd inverses | e mod 8 | Before either flag | 181 alone | 727 alone | Both | Example e mod 364 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 48 | 0 | 91 | 46 | 50 | 23 | 16 |
| 48 | 5 | 91 | 46 | 47 | 23 | 1 |
| 49 | 0 | 91 | 45 | 49 | 21 | 4 |
| 49 | 5 | 91 | 45 | 47 | 23 | 13 |

The flags narrow the address set but **do not veto either tape**. Knowing a *specific observed pair of values* would select at most one qualifying address, but these tapes supply square constraints, not observations of those values. The 75-layer exclusion uses other prime flags. This table separates the two uses of the clock on actual tapes.

Append this replay to the arithmetic-only part of the [86-step landing-5 gate](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md), before its `if(process.argv[2]==="--bank")` line, replacing the rest:
```js
const tapes=[[4,75,48,"-676758795896143488440853","001110001111110000101101101101101001101100111100111101111110111111010101011",7,"3173725123375401132469083","-1235123897434251057484380"],[4,75,49,"-1147291478993829690963711","001110001111110000101101101101101001101110110100111111110111111110101101011",7,"7481113049526516665090577","-2822386783608152398094292"]];
const table=[];
for(const t of tapes){
 const [F,A,B,ph]=v_classes(t),classes=getJoint(ph);
 const flags=bs.filter(x=>x[0]===181||x[0]===727).map(([p,Z,d,D,V,sq])=>
  [d,V.map(v=>sq[Number(v_mod(F*(A*BigInt(v)+B),Z))])]);
 for(const branch of [0,5]){
  const opts=Array.from({length:364},(_,i)=>i).filter(e=>e%4===branch%4&&classes.some(([r,m])=>(BigInt(e)-r)%v_gcd(m,364n)===0n));
  const masks=flags.map(([d,v])=>opts.filter(e=>v[e%d]));
  const common=masks[0].filter(e=>flags[1][1][e]);
  table.push([t[2],branch,opts.length,masks[0].length,masks[1].length,common.length,common[0]]);
 }
}
assert(JSON.stringify(table)===JSON.stringify([[48,0,91,46,50,23,16],[48,5,91,46,47,23,1],[49,0,91,45,49,21,4],[49,5,91,45,47,23,13]]));
```
