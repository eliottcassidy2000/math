# Exact escape identity for the atomic Artin budget

Companion to [the weighted limit and two tails](https://github.com/eliottcassidy2000/math/commit/6b47b8560c65f0f7fe69534264f766f402d06ce7). All prime probabilities below are for p≤X, p≡5 mod 8. Let μ_X be the law of S(p), the finite set of odd prime factors of the index of 2. Let μ be the law of the independent Bernoulli set described in the weighted note. The weight map S ↦ sum_(ℓ in S) (log ℓ)/ℓ is one-to-one on this countable state space, so it preserves total variation.

Write E_Y for the event that there is an index prime larger than Y. Then exactly

    limsup_(X→∞) ||μ_X−μ||_TV = lim_(Y→∞) limsup_(X→∞) μ_X(E_Y).

For the upper bound couple the finite labels (ℓ≤Y) at cost their total variation, then couple arbitrarily on the rare tails; the upper bound is the finite-label distance plus μ_X(E_Y)+μ(E_Y). For the lower bound test E_Y itself; its mass difference is bounded by total variation. The finite labels converge for each Y, and μ(E_Y)→0. Taking limits proves equality. In particular an all-gate extension needs control of the *presence* of a large prime, not its weighted expense. The atom at zero asks for less than full-law TV: it is enough to rule out escape on the no-small-gate fibre.

More precisely write A=μ(S=∅), and P_X=μ_X(S=∅), the relative primitive-root proportion. Then

    limsup_(X→∞) (A−P_X)
      = lim_(Y→∞) limsup_(X→∞) μ_X(E_Y and no mark ≤Y).

For fixed Y simply subtract the genuine empty mass from the mass of the truncated empty label. The latter tends to A_Y=product_(3≤ℓ≤Y)(1−ρ_ℓ); A_Y→A. The same identity is valid for the liminf. This identifies the exact fibre of the missing arithmetic estimate. Global escape could occur predominantly on nonempty low-prime fibres without destroying the primitive-root proportion, so the two criteria must not be identified.

A simple numerical check of the model constants (not a tail theorem):

```js
const X=1000000,s=new Uint8Array(X+1);
let logA=0,mean=0,c=-0.5772156649015329-Math.log(2)/2;
for(let q=2;q<=X;q++)if(!s[q]){
  for(let j=q*q;j<=X;j+=q)s[j]=1;
  c-=Math.log(q)/(q*(q-1));
  if(q===2)continue;
  let rho=1/(q*(q-1));
  logA+=Math.log1p(-rho);
  mean+=rho*Math.log(q)/q;
}
console.log({atom:Math.exp(logA),mean,farTailConstant:2*Math.exp(-c)});
```
