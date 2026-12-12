# All power-coincidence degrees for elliptic Weil polynomials

Fix a prime power q. Compare distinct polynomials T²−aT+q and T²−bT+q for integers a,b with |a|,|b|≤2sqrt(q). In particular this includes any two elliptic curves over the same finite field. A coincidence at degree d means that the unordered two roots, each raised to d, agree; it is a statement about spectra, not a classification of curve isomorphisms or lattice comparisons.

**Gcd-one consequence.** Distinct elliptic spectra can agree on a bank of positive extension degrees with gcd one **only in odd powers of characteristic three, and only for the opposite traces a=−b with a²=3q**. In that case the degrees of agreement are exactly the multiples of 2 or 3. Thus when the hypotheses include weight one, rank two, integral trace, and determinant q, the abstract odd-prime parity constructions do not give additional gcd-one counterexamples. This extends [the quadratic-twist criterion](https://github.com/eliottcassidy2000/math/commit/1a3670e731a065d65fe60c530f4233321451df42) from twists to arbitrary pairs of candidate traces.

## Non-torsion normalized roots

Write a normalized eigenvalue as α/sqrt(q), where α is a root of the first polynomial; the other root is its complex conjugate. If one normalized spectrum consists of roots of unity and the other does not, they cannot coincide after any power.

Suppose neither normalized spectrum is torsion and there is a coincidence. No positive power of either unnormalized eigenvalue is real: otherwise (α/conj(α))^d=1. Consequently a powered eigenvalue still generates its original imaginary quadratic field. Matching one powered eigenvalue gives a common field K and a choice β from the second spectrum with β/α a root of unity in K. The choice between β and conj(β) is unique because β/conj(β) is not torsion. Thus every coincidence occurs exactly when d is divisible by the order of β/α. Roots of unity in an imaginary quadratic field have possible orders 1,2,3,4,6; the distinct-spectrum case excludes 1. If no such choice exists the set of coincidences is empty. This gives one divisor, never a genuine union of incomparable divisors.

## Torsion normalized roots

Let ζ=α/sqrt(q). If ζ is a root of unity then a²/q−2=ζ²+ζ^(−2) is a rational algebraic integer in [−2,2]. Thus a²/q∈{0,1,2,3,4}; conversely each case yields roots of unity. This also proves directly that the next list is exhaustive, without needing all listed traces to occur for any particular q.

* **q a square:** the possible root orders are respectively 4 (trace zero), 3 or 6, and 1 or 2 from a/sqrt(q)=±1 and ±2. Each normalized order determines the unordered pair uniquely. If two such orders are r,s, agreement is exactly when r/gcd(r,d)=s/gcd(s,d). This is one divisibility condition: for every prime whose exponents in r,s differ, require the larger of those exponents in d.
* **q an odd power of 2:** the possible traces are zero and ±sqrt(2q), with normalized orders 4 and 8. Zero versus a nonzero trace requires 8|d, by comparing orders. The opposite nonzero traces correspond to ζ and ζ³ for primitive ζ of order 8, up to inversion. Equality is precisely 8|2d or 8|4d, i.e. 2|d.
* **q an odd power of 3:** the possible traces are zero and ±sqrt(3q), with normalized orders 4 and 12. Zero versus a nonzero trace requires exactly 3|d: this is necessary by order, and after that the common normalized order divides 4 and determines the pair. The opposite nonzero traces correspond to ζ and ζ⁵ for primitive ζ of order 12. Equality is 12|4d or 12|6d, i.e. 3|d or 2|d.
* **All other nonsquare q:** the sole torsion trace is zero.

A single nontrivial divisor cannot accommodate a gcd-one bank. The exceptional union can, for example with degrees 2 and 3. The two curves y²=x³−x±1 over F₃ realize traces ±3, and base change preserves opposite nonzero traces at odd degrees coprime to 3. At odd degrees divisible by 3 this particular pair instead meets at trace zero. The classification above only asserts the form of an exceptional pair when one exists. No claim about its global realization as companions.

## Realize the exceptional pair over every odd power of three

For q=3^f with f odd, choose a in F_q with field trace Tr(a)≠0 and use E_a: y²=x³−x+a and E_(−a). This does not require that a be in F₃. Choose c in the algebraic closure with c³−c=a. Translation by c identifies E_a with E_0; conjugating q-Frobenius then multiplies the Frobenius of E_0 by the translation automorphism with shift c−c^q=−Tr(a), an element of F₃. The opposite curve uses the inverse automorphism.

These translations fix the point at infinity, have order three, preserve the canonical principal polarization, and commute with q-Frobenius of E_0. On any rational Tate space away from 3 a nontrivial translation has determinant one and is not identity (a nonzero elliptic endomorphism cannot kill all the prime-power torsion). Its eigenvalues are therefore the two primitive cube roots. The curve E_0 has trace zero over F₃ by its four points, hence over odd powers has eigenvalues ±i sqrt(q). On its two eigenspaces the inverse translation acts by exchanging the two cube roots, giving the two distinct traces ±sqrt(3q). The same cocycle also gives isomorphism of E_a and E_(−a) over extensions divisible by 3; even degrees kill the quadratic twist. This fills the existence gap left by simply base-changing the F₃ pair at degrees divisible by 3.

## Replay

The comparison uses the exact integral recurrence S_0=2, S_1=a, S_d=a S_(d−1)−q S_(d−2), which determines the two-root polynomial along with determinant q^d. The script checks 1,433,736 degree comparisons for all integral Hasse traces at 35 sample field sizes, including traces that need not occur for actual elliptic curves.
```js
const values=[];
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
 for(let q=p,f=1;q<=729;q*=p,f++)values.push([q,p,f]);
}
const D=36,gcd=(a,b)=>b?gcd(b,a%b):a;
const ord=(a,q)=>{
 const X=a*a;
 if(X===0)return 4;
 if(X===q)return 3+(a>0?3:0);
 if(X===2*q)return 8;
 if(X===3*q)return 12;
 if(X===4*q)return a>0?1:2;
 return 0;
};
let checks=0,pairs=0,gcdOne=0;
for(const [q,p,f] of values){
 const box=Math.floor(2*Math.sqrt(q)),A=[];
 for(let a=-box;a<=box;a++){
  const X=[2n,BigInt(a)];
  for(let d=2;d<=D;d++)X.push(BigInt(a)*X[d-1]-BigInt(q)*X[d-2]);
  A.push([a,ord(a,q),X]);
 }
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const [a,r,X]=A[i],[b,s,Y]=A[j];pairs++;
  const r0=(!r&&!s)?[2,3,4,6].find(d=>X[d]===Y[d]):null;
  let G=0;
  for(let d=1;d<=D;d++){
   let pred=false;
   if(r&&s){
    if(f%2===0||r!==s)pred=r/gcd(r,d)===s/gcd(s,d);
    else if(r===8)pred=d%2===0;
    else if(r===12)pred=d%2===0||d%3===0;
    else throw Error('duplicate unsupported');
   }else if(!r&&!s)pred=!!r0&&d%r0===0;
   if((X[d]===Y[d])!==pred)throw Error(JSON.stringify({q,a,b,d}));
   if(pred)G=gcd(G,d);
   checks++;
  }
  if(G===1){if(p!==3||f%2!==1||a!==-b||a*a!==3*q)throw Error('gcd-one mismatch');gcdOne++;}
 }
}
console.log({fieldSizes:values.length,tracePairs:pairs,checks,gcdOne});
```
