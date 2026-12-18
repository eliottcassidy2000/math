# Exact trace census for the Lucas prime-power return clock

The [prime-power spacing formula](https://github.com/eliottcassidy2000/abstract-structures/blob/39bab441259e6145ab1ceb302f5ebcc8d068c02e/concepts/rooted-cycle-observations/periodic-dark-poles-exact-prime-power-return-clock.md) separates the marked-entry valuation from two trace data: the first return index r modulo ℓ and the valuation e at that return. Here is the exact distribution of (r,e) when the **trace**, not the matrix or the mass profile, is sampled uniformly modulo ℓ^k.

Let S_0=0, S_1=1, S_(n+1)=tS_n−S_(n−1). Use e truncated at k. For an odd prime:

- For each divisor r>1 of (ℓ−1)/2 or (ℓ+1)/2 there are exactly φ(r) classes of t modulo ℓ with that first return. In each such class, exactly ℓ^(k−j) lifts mod ℓ^k have e≥j, for 1≤j≤k. Thus the conditional tail is ℓ^(1−j).
- The two remaining classes t=±2 have r=ℓ. For ℓ≥5, e is identically 1. At ℓ=3, their conditional tails are geometric just as above.

At ℓ=2, the even trace class has r=2 with conditional tail 2^(1−j); the odd class has r=3 with conditional tail min(1,2^(3−j)). In particular the exceptional repeated-root class at an odd prime is usually **more rigid**, whereas odd traces at 2 start with a three-digit plateau. These statements make no assertion of independence from the marked-entry valuation in a chosen matrix ensemble.

## Proof

For distinct roots choose α with t=α+α^(-1). As in the [finite-field square-order test](https://github.com/eliottcassidy2000/math/blob/564e328caccdec60186efec6f8125936aa8d2e20/research/tournament-clock-return-length-finite-field-square-order.md), r is the order of α² in the split torus of size ℓ−1 or the norm-one torus of size ℓ+1. In the respective square subgroup, φ(r) elements have order r. Each has two α lifts; the resulting 2φ(r) values of α form inverse pairs, with no fixed points since r>1. Each pair gives one trace, proving the count. The two subgroup orders (ℓ±1)/2 are coprime, so their named ranks r>1 do not overlap.

The polynomial S_r(t) is (α^r−α^(-r))/(α−α^(-1)). Its numerator vanishes at the trace in question and its derivative with respect to α is 2rα^(r−1), a unit. Both the denominator and the derivative of t with respect to α are nonzero; hence S_r has a simple trace root. One unique residue class at each precision survives, giving the tail.

If t=±2 modulo ℓ, then r=ℓ by the repeated-root formula S_n(±2)=(±1)^(n−1)n. Frobenius in characteristic ℓ gives S_ℓ(t)≡(t²−4)^((ℓ−1)/2) as a polynomial: the numerator is (α−α^(-1))^ℓ before dividing. For ℓ≥5 its derivative is zero at both repeated roots, so all lifts have S_ℓ(t)≡ℓ mod ℓ² by Taylor expansion at ±2. At ℓ=3, S_3=t²−1 has a simple root in both classes instead.

At 2, the first return for even t is S_2=t. For odd t, the first return is S_3=t²−1. Exactly one of t−1,t+1 has valuation 1 and the other has valuation at least 2. For j≥3 the condition e≥j is therefore t≡±1 modulo 2^(j−1). This gives the claimed tails.

This is a trace count for a local periodic recurrence, not a claim about periods of Collatz or hardness of a cryptographic group.

## Replay

Checks 128,088 traces across eleven prime-power moduli, including both exceptional small primes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length;
let tests=0;
for(const [l,k] of [[2,9],[3,6],[5,5],[7,4],[11,4],[13,4],[17,3],[19,3],[23,3],[29,3],[31,3]]){
 const q=l**k,M=x=>(x%q+q)%q,A={};
 for(let t=0;t<q;t++){
  let a=0,b=1,r=1;while(b%l){[a,b]=[b,M(t*b-a)];r++;if(r>l+1)throw Error("rank");}
  let e=0,c=b;while(e<k&&c%l===0){c/=l;e++;}
  (A[r]??=Array(k+1).fill(0))[e]++;tests++;
 }
 for(const [rs,freq] of Object.entries(A)){
  const r=+rs;let rCount,pred;
  if(l===2){
   if(r!==2&&r!==3)throw Error("dyadic rank");
   rCount=q/2;pred=j=>r===2?2**(k-j):Math.min(q/2,2**(k+2-j));
  }else if(r===l){
   rCount=2*l**(k-1);pred=j=>l===3?2*l**(k-j):j===1?rCount:0;
  }else{
   if((l-1)/2%r&&(l+1)/2%r)throw Error("rank");
   rCount=phi(r)*l**(k-1);pred=j=>phi(r)*l**(k-j);
  }
  if(freq.reduce((a,b)=>a+b,0)!==rCount)throw Error("rank count");
  for(let j=1;j<=k;j++)if(freq.slice(j).reduce((a,b)=>a+b,0)!==pred(j))throw Error([l,k,r,j,freq,pred(j)]);
 }
}
console.log(tests);
```
