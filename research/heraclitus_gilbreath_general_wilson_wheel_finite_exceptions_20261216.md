# Wilson's finite-exception test for a constant-tail prime packet

The [exact terminal cap-18 calculation](https://github.com/eliottcassidy2000/math/blob/d7b163b466ef8300308807e6bdf6fbe63b657a6c/research/heraclitus_gilbreath_exact_flag_primorial_three_exceptions_20261216.md) extends to general fixed heads and ends. In particular the [earlier six-head periodic cap-18 packet](https://github.com/eliottcassidy2000/abstract-structures/blob/53637cc874baf04a0e7f860528a589158740d71f/abstract-concepts/gilbreath-cap-eighteen-wheel-primorial-or-double.md) has **no primorial exceptions above tail length 348**. For all L≥1 the following is the exact list of (tail length, necessary multiplier above the odd primorial):
```
[[1,3],[2,6],[3,4],[4,5],[5,2],[6,2],[10,2],[15,2],[16,2],[36,2],[52,2],[82,2],[136,2],[315,2],[316,2],[348,2]]
```
All other positive tail lengths have multiplier one. These are local prime-wheel costs, not consecutive-prime constructions.

## General statement

Mark n consecutive indices j from zero, with fixed head and end offsets, and L identical middle offsets C. All offsets are even and their finite set is assumed prime-admissible. Let e be the number of indices outside the constant run. Consider x+2jA+C_j, where A=P_L is the odd primorial through L. Every odd prime up to L must divide A because the middle run would otherwise fill the residue field; divisibility suffices at that prime by the offset hypothesis. Parity is harmless. A prime p>L+e never sees enough marks to obstruct. Thus the only possibilities are p=L+d, 1≤d≤e.

When A is invertible at p, subtract C and rescale by b=(2A)^(-1). The middle indices fill an interval of length L modulo p. Each missing index imposes, for every outside mark, a rational candidate for b; a right mark's index is reduced by replacing L with −d. For fixed d all numerators, denominators and cross determinants are bounded independently of L. Consequently for large p, the bad classes are exactly the fixed rational candidate values that cover every missing index, reduced modulo p. Write any corresponding bad A class as r=a/b₀ in lowest terms.

Let M be the product of those j∈{1,…,d−1} for which p−j is an odd prime. Wilson fixes the square of the full odd primorial below p: writing m=(p−1)/2, pairing the two halves gives (m!)²≡(−1)^(m+1), and the product of the even residues is 2^m m!, whose square is (m!)². Going from the full odd primorial to P_L divides by the primes p−j in this chosen set, so
```
P_L² ≡ (−1)^(m+1) M^(−2) (mod p).
```
A bad class r for P_L therefore forces p to divide one of the integers a²M²±b₀². There are only finitely many such integers over all fixed d and all gap-primality patterns. **Unless aM=±b₀ for a matching pattern, this proves that the exceptions are finite and gives an effective bound.** In the degenerate case the equation supplies no upper bound; a positive-sign Wilson square and the actual primorial sign may still restrict obstruction. The test does not assume that eligible gap-primality patterns occur infinitely often.

## Apply it to the six-head periodic packet

The earlier pinned table gives bad classes only for d=1,2 once p>700. It writes the classes as 4A∈{−28,−35,−44,−52,−72}, with only −35 allowed when d=2. For d=1,2 the intermediate product M is one (the only possible intervening integer is p−1, even). Hence at an exceptional large p, one of |r²±16| vanishes modulo p for r in the displayed integer set. These nonzero integers are all at most 5200. The positive-length finite check therefore proves there are no exceptions after its cutoff; its last observed exception is 348.

```js
const H=[0,0,4,18,34,34], primes=[];
for(let p=3;p<=5206;p+=2)
  if(!primes.some(q=>q*q<=p&&p%q===0)) primes.push(p);
function good(L,k){
 for(const p of primes)if(L<p&&p<=L+6){
  let a=k;
  for(const q of primes){if(q>L)break; a=a*q%p;}
  const rows=Array.from({length:L+6},(_,j)=>(2*j*a+(H[j]??70))%p);
  if(new Set(rows).size===p)return false;
 }
 return true;
}
const out=[];
for(let L=1;L<=5200;L++){
 const k=[1,2,3,4,5,6].find(k=>good(L,k));
 if(k===undefined)throw Error('no finite multiplier');
 if(k!==1)out.push([L,k]);
}
if(JSON.stringify(out)!==JSON.stringify([[1,3],[2,6],[3,4],[4,5],[5,2],[6,2],[10,2],[15,2],[16,2],[36,2],[52,2],[82,2],[136,2],[315,2],[316,2],[348,2]]))throw Error('exception table');
```
