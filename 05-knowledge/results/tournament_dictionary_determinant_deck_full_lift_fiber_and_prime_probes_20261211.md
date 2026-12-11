# One residue class repairs a determinant-weighted tournament; individual marks are set cover

**PROVED (marked primitive rank-two integral frames).** The oriented determinant deck of primitive marked vectors determines their integral orbit up to one cyclic residue with an exact local sieve. If individual coordinate probes rather than a linear combination of marks are allowed, their exact worst-case number is a set-cover number on the primes supporting the ambiguity. This sharpens the [index-four collision](cauchy_shear_bank_all_integral_frames_and_sqrt_two_haar_20261211.md#tournament-dictionary-and-archive-draws).

## Full fiber of the determinant deck

Take pairwise nonparallel primitive \(v_0,\dots,v_m\) in an oriented rank-two lattice, \(m\ge1\), with marked signs. Compare frames under oriented integral lattice isomorphisms. The weighted tournament has one vertex per mark, sign of the determinant for orientation, and absolute determinant for edge weight; there are no ties under the assumption. It is equivalent to the complete signed determinant matrix when markings are retained.

Choose an oriented integral basis \((v_0,u)\), write \(v_i=(M_i,N_i)\), and let \(g=\gcd_i |N_i|\). This equals the gcd of the whole determinant deck: all \(N_i\) appear on edges from 0, and all other determinants are divisible by \(g\). Choose any one integral primitive realization of the deck as reference. In every other realization, \(N_i\) is the same, while equality of all determinants forces
\[
 M_i'=M_i+tN_i
\]
for one rational \(t\). Integrality is equivalent to \(t=k/g\) with \(k\in\mathbb Z\). The stabilizer of the first vector in the oriented lattice group acts by integer shears, so precisely \(k\bmod g\) remains. Write \(q_i=N_i/g\). Let
\[
 F_p=\{-M_i/q_i\bmod p: q_i\not\equiv0\bmod p\},\qquad p\mid g.
\]
For \(p\nmid g\) dividing \(N_i\), \(q_i\equiv0\bmod p\) and primitivity is unchanged. For \(p\mid g\) with \(q_i=0\bmod p\), primitivity is also unchanged. Every other condition is exactly \(k\bmod p\notin F_p\). Thus the number of compatible orbits is
\[
 \prod_{p^e\parallel g} p^{e-1}(p-|F_p|).
\]
This formula needs no Haar assumptions or nearby shear chart. Changing reference just translates the residue description. It recovers the two index-four lifts for Cauchy's example: \(M_i=1,\ N_i=4i\), hence only odd \(k\) are forbidden.

## Optimal sidecar and exact mark-query budget

A Bezout combination \(\sum_i c_i q_i=1\) gives one synthetic vector \(w=\sum_i c_i v_i\) with \(\det(v_0,w)=g\). Its coefficient along \(v_0\) modulo \(g\) does not depend on the chosen integral complement \(u\). Its change from the reference is precisely \(k\). Thus a single synthetic residue recovers the orbit, even if no mark alone can do so.

Now restrict probes to the \(v_0\) coefficient of an individual \(v_i\) modulo \(g\). Define an active prime \(p^e\parallel g\) by \(p^{e-1}(p-|F_p|)\ge2\). A mark covers \(p\) exactly when \(p\nmid q_i\). Such a probe recovers \(k\bmod p^e\) by inversion; if \(p\) is inactive, its local value was already known. Conversely if no queried mark covers an active prime, there are indistinguishable lifts with the same responses. For \(e=1\), take two allowed local values. For \(e\ge2\), add \(p^{e-1}\) locally, preserving admissibility modulo \(p\) and annihilating all queried \(q_i\) modulo \(p^e\). Keep all other local values fixed by CRT. The argument applies to every realized transcript of an adaptive algorithm, so adaptation does not reduce the worst-case budget. The exact number of probes is the minimum number of marks covering these active primes.

Arbitrary finite set-cover instances whose subsets cover the universe can occur even in a transitive determinant tournament. Assign a distinct odd prime to each universe element and take their squarefree product \(g\). Choose distinct positive \(q_i\) with \(q_i=1\) modulo the primes in subset \(i\), and \(q_i=0\) at the other primes. Arrange \(\gcd_i q_i=1\): take any admissible distinct values for all but the last, then have the last avoid the finite set of primes outside \(g\) dividing all the earlier values, using CRT. No prime in \(g\) divides all values by coverage. For a one-set instance choose \(q_1=1\). Now take \(v_0=(1,0)\) and \(v_i=(1,gq_i)\); the deck is transitive in sorted order and primitive. Here \(F_p=\{-1\}\) and each prime is active. The minimum mark budget is exactly the original set-cover number. This gives arbitrarily large separations from the one synthetic probe.

The ordinary unmarked object is only a transitive A000568 node. The extra determinant marks retain the oriented rational configuration and the index \(g\), but forget the allowed residue class selecting its integral lift. The synthetic sidecar and the restricted mark budget describe exactly how that loss is repaired; no dynamics or analytic zero inference is intended.

## Erasures and false mark readings

For a fixed bank of individual probes, including a repeated coordinate if repetitions are allowed, the minimum Hamming distance between distinct realizable response words is exactly the smallest coverage multiplicity of an active prime. This is a minimum over all distinct *lifts*, with distance zero allowed when different lifts have identical words. If there is no active prime the lift is already unique. For the lower bound, two distinct lifts differ at some active prime power and every mark with unit quotient at that prime sees the difference. For equality pick the least-covered prime and vary only that local residue. At exponent one choose two allowed classes; at higher exponent add the top digit, preserving primitivity. Every nonunit quotient then annihilates the difference; every unit quotient sees it.

Consequently, a static bank recovers under any E erased readings and F arbitrary wrong readings exactly when every active prime has coverage at least E+2F+1. The lower bound follows by erasing and splitting the disagreeing coordinates of a minimum-distance pair; the upper bound follows from unique decoding. This is prime multicover, not the Gray-cycle construction for Hadwiger phases. It is the corresponding erasure test for this different marked invariant.

## Replay

Node; 38,544 exact three-mark examples compare the prime-sieve count with enumeration and check the determinant collision identities.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let probes=0;
for(let g=1;g<=48;g++)for(let a=1;a<=10;a++)for(let b=a+1;b<=15;b++)for(let c=b+1;c<=20;c++){
 if(gcd(gcd(a,b),c)!==1)continue;
 const Q=[a,b,c], good=[];
 for(let k=0;k<g;k++)if(Q.every(q=>gcd(1+k*q,g*q)===1))good.push(k);
 let prod=1;
 for(let p=2;p<=g;p++)if(g%p===0&&Array.from({length:p-2},(_,j)=>j+2).every(j=>p%j)){
  let z=g,power=1;while(z%(p*p)===0){power*=p;z/=p}
  const F=new Set();for(let k=0;k<p;k++)if(Q.some(q=>(1+k*q)%p===0))F.add(k);
  prod*=power*(p-F.size);
 }
 if(prod!==good.length)throw Error('CRT count');
 for(const k of good)for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++)
 if((1+k*Q[i])*g*Q[j]-(1+k*Q[j])*g*Q[i]!==g*(Q[j]-Q[i]))throw Error('det');
 probes++;
}
console.log({probes});
```
