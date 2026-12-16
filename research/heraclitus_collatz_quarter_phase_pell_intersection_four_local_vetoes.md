# Four local vetoes for the published quarter-phase Pell intersection

The [alternate-root fourteen-product construction](https://github.com/eliottcassidy2000/abstract-structures/blob/0711ad4ea116e881713c2f2f479ff1684f215a4a/abstract-concepts/collatz-quarter-phase-fourteen-distinct-products-alternate-root.md) is valid on its own root progression. Its **published factor-balancing congruences** are incompatible with the old root N=(2124·6144T+j)(6144T+1) on both rails. In fact each of its two exceptional-product auxiliary primes obstructs the intersection separately. This does not exclude the bare equation N=2773g z² without those congruences, other balancing primes, or 14-product banks using a different exceptional product. The [finite T=1 banks](https://github.com/eliottcassidy2000/math/blob/faa7e9c829414661b21b1ff24b139736a4b915c6/research/ramanujan_collatz_quarter_phase_fourteen_distinct_product_owners.md) are unaffected.

In the alternate-root proof, the exceptional product is factored using one divisor of 2773z−1 and one divisor of 2773z+1. At either auxiliary prime ℓ this forces 2773z≡±1, and hence N≡g/2773 (mod ℓ). Writing t=6144T, the old root must solve
```
(2124t+j)(t+1) ≡ g/2773 (mod ℓ).
```
As ℓ divides neither 2124 nor 2773, the quadratic must have square discriminant
```
Δℓ = (2124−j)² + 8496g/2773  (mod ℓ).
```
The four published auxiliary primes fail that square test:
```
plus   j=4915, g=7:    ℓ=26203 → Δ=10199;  ℓ=7001  → Δ=2654
minus  j=1229, g=17:   ℓ=70019 → Δ=69602;  ℓ=12007 → Δ=5294
```
All yield Euler criterion −1, so neither an affine reparameterization nor any Pell subsequence can realize **these exact CRT conditions**. This local obstruction is stronger than the old affine-factor restriction for this one family: it places no condition on how T or the coordinates depend on the Pell parameter. An original-root lift of the same exceptional-product scheme has to replace both balancing primes by primes passing this test, and still has to solve the global Pell intersection separately.

```js
const pow=(a,n,p)=>{let x=1n;for(;n;n>>=1n){if(n&1n)x=x*a%p;a=a*a%p;}return x;};
for(const [j,g,p,want] of [
 [4915n,7n,26203n,10199n],[4915n,7n,7001n,2654n],
 [1229n,17n,70019n,69602n],[1229n,17n,12007n,5294n]
]){
 for(let q=2n;q*q<=p;q++)if(p%q===0n)throw Error('prime');
 const v=((2124n-j)**2n+8496n*g*pow(2773n,p-2n,p))%p;
 if(v!==want||pow(v,(p-1n)/2n,p)!==p-1n)throw Error('local veto');
}
```
