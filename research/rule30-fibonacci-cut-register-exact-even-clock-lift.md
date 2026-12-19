# The Fibonacci cut register on an even shift clock

The [odd Mersenne clock law](https://github.com/eliottcassidy2000/math/blob/06d40a1ad06a907238a51ffbd4785dc8145c8101/research/euler-rule30-fibonacci-register-mersenne-period.md) extends exactly to even clocks. Write T(n,e) for the period of the initial pair (1,1) under (a,b) -> (b,b+z^e a) in F_2[z]/(z^n-1), with e>=1. Let n=2^s q with q odd, and v=nu_2(e). Then

    T(n,e) = 2^max(0,s-v) T(q/gcd(q,e),1).

In the Rule 30 moving-cut register e=2, so **doubling an odd clock does not change its period**. Each further clock doubling doubles the period. In particular shift clocks 3, 6, 12, 24, 48 give periods 15, 15, 30, 60, 120. Allowing arbitrary local thickness h in (z^q-1)^h gives the same formula with s replaced by ceil(log2 h).

## Local period calculation

Extend the coefficient field so that all q-th roots of unity and both eigenvalues at each root are present. This preserves every equality of states. Because the odd-root polynomial is separable, the ring with thickness h decomposes into local factors at each root z=ζ, each with parameter ε=z-ζ and ε^h=0. The characteristic polynomial of the update is X²+X+z^e. Its two residue eigenvalues are distinct and neither is 0 nor 1.

In the formal power series lift put H=z^e-ζ^e. If e=2^v u with u odd then H has valuation 2^v exactly, since the linear coefficient of (ζ+ε)^u is nonzero. For one chosen residue eigenvalue λ_0, lift to

    λ = λ_0 + H + H² + H⁴ + H⁸ + ... .

This solves the characteristic polynomial, and the second eigenvalue is λ+1. Both lifts differ from their residue by a term of exact valuation 2^v. The eigenvectors (1,λ) and (1,λ+1) have determinant 1. The coordinates of the state (1,1) in this basis are λ and λ+1, both units. Thus the return period is the least common multiple of the orders of the two lifted eigenvalues, not merely bounded by it.

If L is the odd order of the residue eigenvalue, λ^L-1 has valuation 2^v: the linear binomial coefficient is 1 and higher terms have higher valuation. Raising to a power of two multiplies this valuation by that power; raising to any further odd power does not change it. The exact local factor above L is therefore the least power of two p with p 2^v >= h. This factor is common to every component. The residues ζ^e exhaust the subgroup of order q/gcd(q,e), so the least common multiple of the odd base orders is T(q/gcd(q,e),1). Combining the components proves the formulas.

This extends the weight-register arithmetic, not any period statement for the Rule 30 center sequence. The period detects whether the clock can see the first nilpotent terms of the weights; it does not predict the interior source bits.

## Direct cyclic-register replay

```js
function period(n,e){
 const w=BigInt(n), mask=(1n<<w)-1n, j=BigInt(e%n);
 let a=1n,b=1n;
 for(let k=1;k<=2e6;k++){
   const rot=((a<<j)&mask)|(a>>(w-j));
   [a,b]=[b,b^rot];
   if(a===1n&&b===1n)return k;
 }
 throw [n,e];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const v2=a=>a%2?0:1+v2(a/2);
let count=0;
for(let q of [1,3,5,7,9,15,21,31])
 for(let s=0;s<=4;s++)for(let e=1;e<=12;e++){
  const pred=(2**Math.max(0,s-v2(e)))*period(q/gcd(q,e),1);
  const got=period(q*2**s,e);
  if(got!==pred)throw [q,s,e,got,pred];count++;
 }
console.log({count,example:[3,6,12,24,48].map(q=>period(q,2))});
```
