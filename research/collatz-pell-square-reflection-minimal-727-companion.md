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
