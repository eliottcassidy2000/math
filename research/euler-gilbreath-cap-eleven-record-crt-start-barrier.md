# The certified cap-eleven record word forces one start class through 47

The [all-prime cap-eleven certificate](https://github.com/eliottcassidy2000/math/commit/f095e75cbd20aa0a7d7dceff694e7e6cdf97e7d8) exhibits an admissible word with 137 lane-zero transitions, 141 sites and span 1826. For **this specific word**, every odd prime through 47 has exactly one legal start residue, not just at least one. Combined with parity, the named word can appear on primes above 47 only at starts
\[
 N\equiv 523335099538278551\pmod{614889782588491410}.
\]
In particular there is no earlier start above 47, even allowing extra primes between the marked sites. Reversal gives least positive representative \(91554683050211033\) in the same modulus. This lower bound is about the exhibited word and its reversal, not every possible attaining word.

The certificate is mechanical: take the exact half-gap word from the linked file, double its cumulative offsets, and at each odd prime \(p\le47\) retain starts \(a\) for which no marked \(a+z\) is zero mod \(p\). The resulting residues in ascending prime order are
\[
 (2,1,6,7,4,5,9,9,14,13,30,13,19,2)
 \quad\text{at}\quad
 (3,5,7,11,13,17,19,23,29,31,37,41,43,47).
\]
Start at odd residue one modulo two and combine those residue/modulus pairs by CRT. Reversal replaces each offset \(z\) by \(1826-z\), so the start residue becomes \(-N-1826\) modulo the product. For forward orientation, of the 773 unmarked even offsets strictly inside the span, 651 are already forced composite by these same primes, leaving only 122 unscreened odd sites at an odd start. This does not assert those sites contain primes or do not. At larger primes the first three legal-start degeneracies are: four residues at 53, three at 59, and two at 61. Thus beyond 47 the same fast start filter can branch rather than requiring a fresh tuple search.

A replay, with \(\texttt{gaps}\) taken verbatim from the source:

~~~js
const z=[0]; for(const h of gaps)z.push(z.at(-1)+2*h);
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
let n=1n,m=2n; const legal=[];
for(const p of P){
 const a=Array.from({length:p},(_,i)=>i).filter(i=>z.every(h=>(h+i)%p!==0));
 if(a.length!==1)throw Error([p,a]);
 legal.push(a[0]); const q=BigInt(p);
 while(n%q!==BigInt(a[0]))n+=m;
 m*=q;
}
const marks=new Set(z);let blocked=0,open=0;
for(let h=2;h<z.at(-1);h+=2)if(!marks.has(h)){
 if(P.some((p,i)=>(legal[i]+h)%p===0))blocked++;
 else open++;
}
if(n!==523335099538278551n||m!==614889782588491410n
 ||(m-n-1826n)!==91554683050211033n||blocked!==651||open!==122)throw Error("certificate");
~~~

All-odd marked sites force an odd start for prime tuples beyond 47. Initial starts at or below 47 can be excluded for this word by its first three half-gaps (10,11,7), which do not match the first three actual half-gaps at any of those finitely many starts. This is a lower height barrier for a named maximal word, not a proof of its eventual prime realization.
