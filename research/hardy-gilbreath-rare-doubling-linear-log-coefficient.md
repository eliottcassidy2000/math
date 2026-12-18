# The linear logarithmic term for rare doubling

Use the [dyadic geometric-debt representation](https://github.com/eliottcassidy2000/math/blob/704d45f4075d4099973054f8dd544f9a89693b79/research/weil-gilbreath-prefix-biased-survival-dyadic-geometric-budget.md). For fixed initial height n≥1, let S_p(n) be survival for doubling probability p. Put L=log(1/p) and c=log 2. Then
```
log S_p(n)
  = -L²/(2c) - L log L/c
    + [ (1+log(c n))/c - 1/2 ] L + O_n(√L).
```
In particular the starting height first enters at the linear order, with coefficient log(n)/log 2. This is a probability for the synthetic prefix automaton, not a prime or Collatz distribution.

## The product with bounded error

Write D=Σ_i 2^(-i)W_i for the geometric debt and put Φ(u)=E exp(−uD). For u≥1 set x_i=u2^(-i), a=log u. Uniformly for p≤1/2, the log factor log[p/(1−(1−p)e^(-x_i))] equals the following reference value up to summable error:
- x_i≥1: reference −L, error O(e^(-x_i));
- p≤x_i<1: reference −L−log x_i, error O(x_i+p/x_i);
- x_i<p: reference 0, error O(x_i/p).

The first sequence doubles when read backward; the other errors are geometric away from the region endpoints, so the total error is O(1). The reference sum equals −B(L+a)+B(a), where B(z)=Σ_(i≥0)(z−ic)_+. Direct summation with the fractional remainder gives B(z)=z²/(2c)+z/2+O(1) for z≥0. Hence
```
log Φ(u) = -L²/(2c) - L log(u)/c - L/2 + O(1).
```
Exponential Markov at u=L/(c n) gives the displayed upper bound, even with error O(1).

## Lower bound by a tilted interval

Under the law with density exp(−uD)/Φ(u), the W_i remain independent geometric with failure parameter q_i=(1−p)e^(-x_i). The mean and variance are
```
u E_u D     = Σ_i x_i q_i/(1−q_i) = L/c+O(1)
u² Var_u D  = Σ_i x_i² q_i/(1−q_i)² = O(L).
```
For the mean, the middle range has L/c+O(1) terms, each 1+O(x_i+p/x_i); the other ranges contribute O(1). For the variance the middle summands are bounded and the two tails are summable, using the same denominator bounds.

Take u=(L/c+A√L)/n for a fixed sufficiently large A. Then u(n−E_uD)=A√L+O(1). Chebyshev gives probability at least one half under the tilt to the interval [n−2A√L/u,n] for large L. Undoing the tilt on that interval lower-bounds log S_p(n) by log Φ(u)+un−O(√L). Changing u from the Markov choice costs at most O_n(√L) in the displayed expression and gives the same linear coefficient. No local limit assumption is needed.

## Numerical sanity check

This only checks the product/tilt ingredients numerically on 2,564 inputs. The error bounds and the survival asymptotic are proved above.
```js
const ln2=Math.log(2);
let checks=0,err=0;
for(const n of [1,2,5,10])for(let L=10;L<=650;L++){
 const p=Math.exp(-L),u=L/(n*ln2);if(u<1)continue;
 let prod=0,mean=0,variance=0;
 for(let i=0;i<Math.ceil((L+Math.log(u))/ln2)+70;i++){
  const x=u*2**(-i), eb=Math.exp(-x), d=p+(1-p)*(-Math.expm1(-x)), q=(1-p)*eb;
  prod-=Math.log1p((1-p)*(-Math.expm1(-x))/p);
  mean+=x*q/d;variance+=(x/d)**2*q;
 }
 const base=-L*L/(2*ln2)-L*Math.log(u)/ln2-L/2;
 if(Math.abs(prod-base)>3||Math.abs(mean-L/ln2)>3||variance>2*(L/ln2+1))throw Error(JSON.stringify({n,L,prod,base,mean,variance}));
 err=Math.max(err,Math.abs(prod-base));checks++;
}
console.log({checks,err});
```
