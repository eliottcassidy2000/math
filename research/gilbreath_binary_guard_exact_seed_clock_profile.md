# Exact seed-by-seed clock profile beyond a binary guard

Take an eventually periodic nonzero binary time trace as the right boundary of an absolute-difference strip, and reset time after the boundary and all L columns to its left are binary and the boundary is periodic. Those L columns now obey x(t+1)=x(t) XOR y(t), with one initial bit per column. Classify **all** 2^L possible seed vectors at this reset. This sharpens [the periodic guard period bound](https://github.com/eliottcassidy2000/math/commit/4b0328c9629987d2b4591dc0781ce47baedbc4d4). The decomposition uses the actual repeated factor of the recurrence, as in [the atlas’s exact periodic parity clock](https://github.com/eliottcassidy2000/abstract-structures/commit/217c9d46e17bf887098ca08c860361fbfe82e5f2).

Write the reduced temporal generating denominator as Q(z)(1+z)^e, over the field of two elements, with Q(1) nonzero. Put b equal to the least positive period associated to Q alone (the least b with Q dividing 1+z^b, or 1 when Q=1) and m the odd part of b. Then:

- The polynomial Q is unchanged for **every** seed and every L. Let r be the new exponent of 1+z.
- If e>0, r=e+L for all seeds. Reset bits can never cancel a pre-existing pole at 1.
- If e=0, the seed counts are 1 at r=0 and 2^(r−1) at each r=1,…,L. In particular exactly one seed keeps the recurrence denominator unchanged, although other seeds can keep the same period.
- The exact least output period is lcm(b, 2^ceil(log₂(max(1,r)))). The exact minimal recurrence order is deg Q+r. The odd period does not depend on the seeds.

For example, at depth L=5 beyond boundary period 3 with pattern 110, the 32 seeds give 2 clocks of period 3, 2 of period 6, 12 of period 12, and 16 of period 24. The arbitrary guard bound would give 24 for all of them. For pattern 100 the pole is already present, so all 32 give 24. These are statements about already-binary columns; they neither bound the time needed to cool nor imply that actual primes provide such a guard.

## Proof

Set f=1+z, Y=N/(Q f^e) in reduced form. The seeded inverse of the time difference is X=(a+zY)/f. Iterating L times gives X_L=(A Q f^e+z^L N)/(Q f^(e+L)), where A is a sum of the L seed bits times z^j f^(L−1−j), j=0,…,L−1. Modulo Q, the numerator is coprime to Q because N and z are; thus none of Q cancels. When e>0 the numerator at z=1 is N(1)=1, so no f cancels either. When e=0 the displayed L seed polynomials form a triangular basis modulo f^L, since z=1+f. Multiplying by the unit Q and adding z^L N gives a bijection from the seed bits to all residues modulo f^L. The zero residue gives r=0; valuation L−r among nonzero residues occurs with multiplicity 2^(r−1). The least period follows by divisibility into 1+z^P over F₂, and degree of the reduced denominator gives the recurrence order.

## Exact finite replay

Enumerate all literal input patterns of periods at most seven and all seed vectors through length six. Integrate by periodic direct simulation, not generating functions. Project the temporal clock onto its 2-primary part by XOR over odd-many shifts by the dyadic part of the period. Repeated XOR differences then count r; the complementary component gives b directly. There are 32,258 checks.

```js
function least(a){for(let d=1;d<=a.length;d++)if(a.length%d===0&&a.every((x,i)=>x===a[i%d]))return a.slice(0,d);}
function integrate(a,b){const out=[];for(let i=0;i<2*a.length;i++){out.push(b);b^=a[i%a.length];}return least(out);}
function invariant(a){
 const n=a.length,d=n&-n,m=n/d;
 let v=a.map((_,i)=>{let x=0;for(let j=0;j<m;j++)x^=a[(i+j*d)%n];return x;});
 const base=least(a.map((x,i)=>x^v[i])).length;
 let e=0;while(v.some(Boolean)){v=v.map((x,i)=>x^v[(i+1)%n]);e++;if(e>d)throw Error("not projected");}return [m,base,e];
}
let checked=0;
for(let p=1;p<=7;p++)for(let w=0;w<(1<<p);w++){
 const a=least(Array.from({length:p},(_,i)=>(w>>i)&1)),[m,base,e]=invariant(a);
 let rows=[a];
 for(let L=0;L<=6;L++){
  const count=new Map();
  for(const b of rows){
   const [k,q,r]=invariant(b);if(k!==m||q!==base)throw Error("odd component period changed");count.set(r,1+(count.get(r)??0));
   if(b.length!==Math.max(base,m*(r<=1?1:2**Math.ceil(Math.log2(r)))))throw Error("period");checked++;
  }
  if(e>0){if(count.size!==1||count.get(e+L)!==(1<<L))throw Error("fixed");}
  else {if(count.size!==L+1||count.get(0)!==1)throw Error("zero profile");for(let r=1;r<=L;r++)if(count.get(r)!==(1<<(r-1)))throw Error("seed profile");}
  rows=rows.flatMap(s=>[integrate(s,0),integrate(s,1)]);
 }
}
if(checked!==32258)throw Error(checked);
```
