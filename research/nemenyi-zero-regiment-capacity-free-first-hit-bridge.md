# A capacity-free first-hit bridge for the zero-regiment Syracuse stack

This note audits James Dean's [Zero-Regiment Calculus Collatz stack](https://github.com/jackyreaps/zero-regiment-calculus/tree/main/collatz), especially its [pure Nat statement](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/CollatzStatement.lean), [projected Syracuse bridge](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentZRSpaceBridge.lean), [multi-cycle drift adapter](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/ZeroRegimentCombined.lean) and [three-block carry synchronization](https://github.com/jackyreaps/zero-regiment-calculus/blob/main/collatz/12_THREE_BLOCK_CARRY_SYNC.md).

The proposed projected operator terminates, but on n≡3 mod4 it replaces the true Syracuse step (3n+1)/2 by (n−1)/2. For n=7 the projected orbit is 7,3,1 whereas the classical odd orbit is 7,11,17,13,5,1; the projected state 3 is not a true iterate. The proof of the projected operator is not a proof of classical Collatz. The pure Nat statement itself isolates odd descent as a hypothesis. We retain the exact spin/carry bookkeeping and remove the impossible capacity assumption from the conditional adapter by a first-hit product identity.

## 1. Capacity-free first-hit lemma

Let x_0=n>1 be odd, x_(i+1)=(3x_i+1)/2^(s_i) the true Syracuse trajectory, and S_k=sum_(i<k)s_i. Multiplication of the actual ratios gives exactly

    2^S_k (x_k/n) = product_(i<k) (3+1/x_i).

If there has been no strict drop below n anywhere through step k, all x_i>=n including x_k; hence

    2^S_k <= (3+1/n)^k.

Thus the single computable strict test 2^S_k n^k>(3n+1)^k proves **some** true iterate x_j<n with 1<=j<=k. No shell-capacity bound, projected state, affine offset estimate, or assumption of descent at step k is needed. The quantifier “some first hit” is essential: a trajectory that already descended before k can later rise.

More generally, for positive odd multiplier m and increment c>0 on any positive-integer trajectory whose normalization divides by 2^s_i, the same proof gives the test 2^S_k>(m+c/n)^k for an earlier strict descent. For the signed decrement c<0 (with positive states and positive numerator), 2^S_k>=m^k already suffices, because every factor m+c/x_i<m. This is one shared certificate for the two signed 3x±1 rails.

## 2. Replace the impossible ZRC capacity receipt

The original conditional bridge in ZeroRegimentCombined.lean requires hCap at every k>=activeWidth x0: 2·3^k<=2^k x0. For fixed finite x0 it eventually fails, and it is particularly unsuitable at k=45(activeWidth+1). The author's Paper 17 explicitly notes the corresponding problem with earlier unbounded capacity premises. A capacity condition is not needed for a first-hit proof.

Their actual `ScrewMultiCycleDrift screwStep` hypothesis is stronger: for n>7, m=activeWidth(n)+1, k=45m, S_k>=73m, plus synchronization. **That hypothesis alone implies classical Collatz**, via the true trajectory identity. For n>=13,

    (3+1/n)^45 <= (40/13)^45 < 2^73,

the last strict inequality is exactly verified by integer exponentiation. Hence 2^S_k>(3+1/n)^k and a first strict descent follows. For 3,5,7,9,11 the explicit Syracuse descent certificates are 3→5→1, 5→1, 7→11→17→13→5, 9→7, 11→17→13→5. Strong induction on n completes the conditional reduction.

We have NOT proved ScrewMultiCycleDrift. Removing hCap repairs the conditional proof interface, not the missing arithmetic drift theorem. In fact for any fixed slope c in (log2 3,2), the unrestricted assertion “every sufficiently large odd n has some k with S_k>=ck” is equivalent to Collatz once the finite smaller seeds have verified descent: the forward implication is the first-hit bound for n past the slope threshold; the reverse follows by continuing the orbit at 1, each further valuation being 2. A fixed horizon such as k=45m is much stronger than existence and may be attacked separately.

The three-block test also admits the same repair. If 2^S_k>=2·3^k and k<=2n, then (1+1/(3n))^k<exp(2/3)<2, so first descent occurs. In particular every horizon k<=3(d+2) with d=activeWidth(n)>=4 obeys k<=2n (check d=4 at n=9, then induct); thus exponential surplus alone suffices across all such bounded shells. This is strictly more flexible than requiring 2^k n>=2·3^k.

## 3. Exact signed block return and its local descent density

The pure Nat streak-exit result says that for odd n+1=2^a q with q odd, a−1 steps of valuation one end on the 1 mod4 rail. Keep the next closing valuation as part of the same named block. For the plus map, after a Syracuse steps,
    n=2^a q−1,   x_a=(3^a q−1)/2^v,   v=v2(3^a q−1)>=1.
For the minus map,
    n=2^a q+1,   x_a=(3^a q+1)/2^v,   v=v2(3^a q+1)>=1.
These identities follow by shifting n by ±1 before each valuation-one step. They are the exact two-sided form of the old Mersenne fuel rule.

Write D=2^(a+v)−3^a. Then 2^v(n−x_a)=Dq−(2^v−1) on plus, Dq+(2^v−1) on minus. Divisibility by 2^v implies:
- D>0: plus cannot increase (may tie), minus strictly decreases.
- D<0: plus strictly increases, minus cannot decrease (may tie).
The dividing valuation is v0=floor(a log2(3/2))+1. A tie is possible only at v0 on plus or v0−1 on minus: a farther exponent makes |D|>2^v−1. Each a therefore gives at most one tied q per rail, negligible in density.

For fixed a, q ranges uniformly over odd integers along each arithmetic rail; since 3^a is invertible mod powers of two, the closing v has geometric law P(v=j)=2^-j for positive j. Conditional on v, the output x_a is again Haar-uniform among odd 2-adic integers: the equation q=(2^v x_a±1)/3^a parametrizes the exact required cylinder, with unit affine slope after division. So every finite sequence of named block pairs (a,v) has the iid weight product 2^(-a-v) in natural asymptotic density. This is a local finite-word result, not uniform independence along one fixed integer trajectory.

Consequently the *strict drop density at the first complete block* on either rail among positive odd starting integers is exactly

    Σ_(a>=1) 2^(-a-floor(a log2(3/2))) = 0.71372549767589...

The error after the first A terms is <=2^-A, and equality exceptions contribute only O(log X) roots below X. This measure retains the actual reset valuation, not just the 45-cell phase or a fixed number of projected steps. It is a quantitative first-block benchmark, not a proof that every starting integer eventually returns below itself.

## 4. Exact checks

```js
const pow=(x,k)=>x**BigInt(k),T=n=>{n=3n*n+1n;while(n%2n===0n)n/=2n;return n};
if(!(2n**73n*13n**45n>40n**45n))throw Error("drift threshold");
for(let n of [3n,5n,7n,9n,11n]){let x=T(n);while(x>=n)x=T(x)}
for(let a=1;a<=30;a++)for(let q=1n;q<=199n;q+=2n)for(let sign of [1n,-1n]){
 let n=pow(2n,a)*q-sign;if(n<=1n)continue;
 let y=pow(3n,a)*q-sign,v=0;while(y%2n===0n){y/=2n;v++}
 // for +1 rail initial n+1=2^a q; for -1 rail initial n−1=2^a q
 let z=n;for(let j=0;j<a;j++){z=3n*z+sign;while(z%2n===0n)z/=2n;}
 if(z!==y)throw Error("macro return");
 let D=pow(2n,a+v)-pow(3n,a);
 if(D>0n&&(sign===1n?z>n:z>=n))throw Error("positive");
 if(D<0n&&(sign===1n?z<=n:z<n))throw Error("negative");
}
let density=0;for(let a=1;a<=60;a++){let r=pow(3n,a),v=0;while(pow(2n,a+v)<=r)v++;density+=2**(-a-v+1)}
console.log(density);
```

Archive roots: [September exact Collatz blueprint audit and nonvacuous descent interface](https://github.com/eliottcassidy2000/math/commit/d63513514bb7ba87ac7837bf8e3b05f02a7e42b9), [aliquot versus Collatz two carries and Mersenne pointwise memorylessness](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee), [Moran function of the inverse families of 27](https://github.com/eliottcassidy2000/math/commit/806f0d3b321807422205a9ec042ac6d616a098a1). The source stack is useful when its genuine arithmetic certificates are respected: a strict projected drop is not a true orbit receipt; the multiplicative first-hit certificate is.
