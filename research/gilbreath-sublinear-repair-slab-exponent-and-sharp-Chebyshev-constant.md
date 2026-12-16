# A two-site outside quota makes the sublinear repair exponent sharp

The [named-slab theorem](https://github.com/eliottcassidy2000/math/blob/0729b65cb6d9d8c6ecef2e30ca34ac67bdd0408f/research/gilbreath-newton-saturation-with-named-slab-quotas.md) suffices with one repair interval of length b^α, α>r/(r+1), at any fixed positive margin. The exponent cannot be lowered in its stated model, even with the largest possible margin 1/2 in the given fractional witness. An explicit instance has a sharp transition constant **4^(r/(r+1))** at this exponent. This constant is for the instance, not for the uniform sufficient theorem.

## Instance and lower bound

Fix r≥1. Let Q be a power of two with Q>r+1. Take b and L multiples of Q with 0<L<b−Q (for instance take b through large powers of two). On slots 0,…,b−1 give the repair slab [0,L) quota L/2; all its positions are allowed. The only allowed sites in the outside slab are u=L and v=b−Q, with quota one. Prescribe the moment vector of weight 1/2 at every allowed site.

The quotas and all binomial moments through r are integers. For k≥1 the repair contribution is binom(L,k+1)/2 and the outside contribution is [binom(u,k)+binom(v,k)]/2. Both are integers by reduction of (1+z)^n mod 2 for n a multiple of Q. The fractional solution has maximum margin everywhere it is allowed.

Let U_r be the second-kind Chebyshev polynomial, and take the monic polynomial P_L(x)=4^(−r) L^r U_r(2x/L−1). If an integral selection exists, the repair slab has to offset half the difference P_L(v)−P_L(u), whichever outside site is selected. Its available signed correction is bounded by half the sum of |P_L(j)| on that slab. Along L=o(b), L→∞,
     
    |P_L(v)−P_L(u)| = (1+o(1)) b^r,
    Σ_(0≤j<L) |P_L(j)| = (4^(−r)+o(1)) L^(r+1).
     
The second identity uses ∫₀¹ |U_r(2x−1)| dx=1: under 2x−1=cos θ it becomes half the integral of |sin((r+1)θ)|. Thus the repair length must be at least (4^(r/(r+1))−o(1)) b^(r/(r+1)). If L stays bounded the contradiction is immediate. An evenly full center alone does not compensate for rounding an outside pair.

## Matching sharpness for this instance

Now take L∼C b^(r/(r+1)) with C>4^(r/(r+1)), again rounded to a multiple of Q. Select the outside left site u. For the repair slab write its deviation from half density as f(j/L). In normalized power moments the required vector is
     
    y_k = (v^k−u^k)/(2 L^(k+1)),  0≤k≤r,
     
which tends to (0,…,0,1/(2C^(r+1))). Define g(x)=sgn U_r(2x−1). Its first r moments of grades 0,…,r−1 vanish: under the angular substitution a polynomial of degree <r times sin θ is a combination of sin(kθ) for k≤r. The odd periodic function sgn(sin((r+1)θ)) has zero full-period Fourier coefficients at those k (its period is 2π/(r+1)); the products with sin(kθ) are even, giving the claim on [0,π]. Since the monic degree-r polynomial differs from x^r in lower degrees, ∫x^r g(x) dx=4^(−r).

Use f₀(x)=a g(x) with a=4^r/(2 C^(r+1))<1/2. Sampling f₀ on the L-site grid gives the required normalized moments up to o(1). Add a polynomial correction of degree ≤r: the normalized Gram matrix on the L-site grid tends to the positive definite monomial Gram matrix on [0,1], so the coefficients and the uniform size of the correction are o(1). This yields the target exactly in the fractional problem, still with a fixed positive margin. After fixing u, the target binomial moments and repair count are integers. Apply the cited named-slab theorem with the *entire remaining board of length L* as the repair slab. Its margin requirement is now O_r(log L/L), so an exact distinct selection exists for sufficiently large b. No assertion at the transition constant itself.

This proves a sharp asymptotic transition for this two-site outside obstruction. It does not prove that the repair exponent is sharp when no outside sites are forbidden. It uses three separate structures: prescribed external quota, normalized interior Gram refit, and a signed polynomial that witnesses the available variation. No estimate about actual primes follows.

## Two finite controls

Here the exact integer replay uses L^r U_r(2j/L−1) without dividing by 4^r; the separation is unchanged.

```js
function U(j,L,r){
 const t=4n*j-2n*L;let p=1n,q=t;
 for(let k=1;k<r;k++)[p,q]=[q,t*q-L*L*p];
 return r?q:p;
}
const abs=x=>x<0n?-x:x;
for(const [r,b,L,Q,expected] of [
 [1,65536n,500n,4n,[260128n,250000n]],
 [2,65536n,3968n,4n,[64550592768n,62476255232n]]
]){
 let cap=0n;for(let j=0n;j<L;j++)cap+=abs(U(j,L,r));
 const need=abs(U(b-Q,L,r)-U(L,L,r));
 if(need<=cap||need!==expected[0]||cap!==expected[1])throw Error("no separator");
}
```
