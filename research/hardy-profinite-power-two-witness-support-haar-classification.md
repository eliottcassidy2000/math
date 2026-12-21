# Almost every profinite exponent has infinitely many witnesses on the power-of-two rail

This extends the [finite-bank extension in each exponent cylinder](https://github.com/eliottcassidy2000/math/blob/3d8ac54433f167908d4748da9b9dc977cf4326b6/research/selfridge-witness-nerve-infinite-clique-profinite-address.md) and complements [Littlewood's perfect antichains](https://github.com/eliottcassidy2000/math/blob/f5472c13be99a210bbc8af4aba950ed7d6815666/research/littlewood-selfridge-profinite-witness-perfect-antichain.md). For k=2^a, a>=0, there is a full classification of the finite-witness addresses and an unconditional Haar-full infinite-witness law. The proof does not assume infinitely many safe primes.

Let m=e+a in the profinite integers. An odd prime p is a witness when 2^m=-1 modulo p, defined using m modulo the finite order of 2. Put s=v₂(m), allowing infinity (the 2-adic component is zero). For s finite let D be the formal odd part of the divisibility data: its q-exponent is v_q(m) for each odd prime q. A finite D means finitely many positive q-exponents, all finite.

* If s is infinite, there are no witnesses.
* If s is finite and D is finite, the entire witness set is exactly the prime-divisor set of the ordinary integer 2^(2^s D)+1. This includes the Fermat-number case D=1, even though the profinite address can differ from the ordinary exponent in all of its unit coordinates.
* If s is finite and D is infinite, the witness set is infinite.

In particular the infinite-witness set has normalized Haar measure one, also relative to every nonempty exponent cylinder; the finite-witness set is null but dense. This is a result for the rail k=2^a, not for k=78,557 or the unresolved smaller multipliers.

## Order test and elementary manufacture of exact rational-prime clocks

If the order of 2 modulo p is 2^u d with d odd, -1 occurs iff u>=1 and m is congruent to 2^(u-1)d modulo 2^u d. Equivalently s=u−1 and d divides D. This immediately proves the first two cases.

For an odd prime q and r>=1 define A=2^(2^s q^(r−1)). The integer Q=(A^q+1)/(A+1) satisfies Q≡q mod A+1. If q divides A+1 then v_q(Q)=1: expansion of (-1+(A+1))^q+1 has first term q(A+1) and all later terms have strictly higher q-valuation. If q does not divide A+1, Q shares no prime with A+1. Thus Q>q guarantees a divisor p not dividing A+1. Its order is exactly 2^(s+1)q^r: it divides twice the new exponent, does not divide the new exponent, and cannot have the previous or smaller q-depth since then p would divide A+1. Here Q>q always, apart from the single case A=2,q=3. Indeed for q>=5, Q>A^q/(A+1)>=2^q/3>q, and for q=3,A>=4 use A²−A+1>=13. If D is infinite, it either contains infinitely many different odd primes or contains every power of some odd prime. The exact-order construction in either case gives infinitely many distinct p. The missing A=2,q=3 case cannot affect infinitude.

## Joint witness law and marked seam

Fix s<infinity, and choose one of the constructed witnesses p_(s,q) for each odd q other than the exceptional q=3 when s=0, using r=1. Because the order has only one odd prime factor q and the shared 2-part has been fixed by s, on the Haar s-cylinder those witness bits are **independent with probabilities 1/q**. For any finite bank J the generating polynomial of the number present is the product over q in J of (1−1/q+z/q); this is a conditional exact CRT factorization. The divergence of the reciprocal-prime sum then gives infinitely many occupied witnesses almost surely (independence and the second Borel–Cantelli lemma). The same argument works after any finite residue prescription, since only finitely many q coordinates are restricted. Finally positive integer exponents are dense and each has finite witness set. Thus the absence of an integral lift is not merely an exceptional constructed address on this rail; it holds almost everywhere while every finite congruence neighborhood admits ordinary lifts.

This is the arithmetic analogue of separating a shared seam from independent coordinates; the fixed 2-adic layer plays the role of a chart mark. The case D=1 and the lone order-six obstruction show where the Fermat and Zsigmondy numerals enter, without claiming anything about the number of Fermat primes.

```js
function fresh(s,q,r){
 const e=(2**s)*q**(r-1), A=2n**BigInt(e), Q=(A**BigInt(q)+1n)/(A+1n);
 const out=[];let n=Q;
 for(let d=3n;d*d<=n;d+=2n)if(n%d===0n){out.push(d);while(n%d===0n)n/=d;}
 if(n>1n)out.push(n);
 const p=out.find(p=>(A+1n)%p!==0n); if(!p)return '-';
 let v=2n,o=1;while(v!==1n){v=2n*v%p;o++;}
 if(o!==2*e*q)throw Error('order');
 return String(p);
}
const rows=[[0,3,1],[0,3,2],[0,5,1],[0,7,1],[0,11,1],[0,13,1],[1,3,1],[1,5,1],[1,7,1],[1,11,1]];
const actual=rows.map(r=>fresh(...r));
if(actual.join()!=='-,19,11,43,683,2731,13,41,29,397')throw Error('witness');

```
