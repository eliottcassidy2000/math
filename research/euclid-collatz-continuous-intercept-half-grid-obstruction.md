# The continuous Collatz envelope has slower survival for every intercept b≤1/2

[Riemann's renewal obstruction](https://github.com/eliottcassidy2000/math/blob/24a369f3e77a6559f9d87a467c4d8c34e4854dba/research/riemann-collatz-small-intercept-continuous-envelope-obstruction.md) shows that small continuous intercepts genuinely differ from the [integer-cylinder intercept-zero theorem](https://github.com/eliottcassidy2000/math/blob/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5/research/heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md). A finite downward-rounded comparison extends the obstruction to **every 0<b≤1/2**, in the actual two-coordinate envelope, not just its scalar upper majorant. For each λ>0 its surviving fair-bit mass is Ω((19319/20000)^t), where 19319/20000=0.96595 exceeds the coefficient-only exponent ρ≈0.965906553.

Use the exact affine coordinate x=bA+B, with x₀=b. Its updates are E:x↦x/2 and O:x↦(3x+1)/2. Having x>b suffices to block the combined certificate, whatever the value of the other coordinate A. After the fixed prefix OO the envelope has survived and x≥5/4, even as b tends to zero.

Track a one-sided integer register i with i/300≤x, capped at 240000. It updates by floor(i/2) and min(240000,floor((3i+300)/2)), and is killed at i≤150. Every surviving register path has x>1/2≥b at all tested prefixes. Start the register at 300 after OO. There is no assumption that the actual orbit is itself on the grid, and the cap can only discard useful height information, not create a false lower bound.

Let A be the unnormalized two-successor operator on the live states 151,…,240000 (a killed child contributes zero). With v=A^63·1, the following exact integer check proves
```text
10000 A v ≥ 19319 v .
```
Since 1≥v/max v, positivity implies A^t·1≥(19319/10000)^t v/max v. Divide by 2^t for fair bits and account for the fixed two-symbol prefix. No eigenvalue estimate or floating-point acceptance is needed. Finally ρ≤ρ(1/2)=(1+√3)/(2√2)<19319/20000, by squaring and using √3<1.7321.

```js
const M=300,N=240000,cut=150;
let v=Array(N+1).fill(0n),w=v.slice();v.fill(1n,cut+1);
for(let k=0;k<64;k++){
 for(let i=cut+1;i<=N;i++)w[i]=v[i>>1]+v[Math.min(N,(3*i+M)>>1)];
 if(k===63){
  for(let i=cut+1;i<=N;i++)if(10000n*w[i]<19319n*v[i])throw Error(i);
  if(w[151]!==479977212295100749n||w[N]!==5933870015229615306n)throw Error("count check");
 }else [v,w]=[w,v];
}
```

This is a lower bound for survival in the continuous *certificate*, not a statement that actual positive integers fail to descend or that 1/2 is the sharp transition.


## Completeness of finite downward grids for strict lower obstructions

[Hardy's scalar-rate theorem](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md) identifies the true continuous envelope rate with the supremum of finite scalar survival rates starting at x=b. The downward-grid method is complete for certifying any rate strictly below that supremum; it is not merely a source of ad hoc lower bounds.

Indeed, choose a finite depth t whose scalar survivor count exceeds (2r)^t for the proposed r. Each surviving word has a strictly positive margin x_j−b at each nonempty prefix; finitely many words and prefixes give one positive minimum margin. Pick a finite cap larger than every height in these paths and a uniform grid fine enough that all downward rounding errors, amplified at each step by at most 3/2, stay below that margin. Start from floor(Mb)/M, allowing a first step from this boundary state, and thereafter require the register to exceed b. Then all the finite survivor words are also accepted by the lower register. Since each ends at or above the initial register, their concatenations survive by monotonicity. The finite graph's rate therefore exceeds r. Every grid rate is a genuine lower bound by monotonicity in the opposite comparison, so the supremum of the grid rates equals the exact rate.

The argument only asserts eventual detection by some finite grid when there is a strict gap; it gives no finite procedure for certifying equality with ρ, nor a uniform quantitative convergence bound as the gap tends to zero.
