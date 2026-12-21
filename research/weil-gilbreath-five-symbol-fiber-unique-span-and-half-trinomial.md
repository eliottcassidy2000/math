# The five-symbol exit fiber has a unique best span and exactly half a trinomial

[Riemann's five-symbol fiber](https://github.com/eliottcassidy2000/math/blob/eba56778f4c4cea0ce1b5fa397ec481f947af51c/research/riemann-gilbreath-five-symbol-exit-fiber-ternary-growth.md) fixes a first half-gap 2 and then l=n−1 odd half-gaps from {1,3,5}, with complete left exit register (2,1,...,1). Write each odd gap as 1+2u and track h=sum u, so the span is 2+l+2h. Let T_l=[x^l](1+x+x²)^l be the central trinomial number. For l>=3 the **unique largest pinned fiber in this register** has size (T_l+1)/2. It occurs at h=l for odd l, h=l−1 for even l. This also maximizes over every exit register with first half-gap 2 and all remaining gaps odd, for l>=3.

## Exact law and unique mode

Put P=1+x+x². The rule “all zeros, or zeros followed by a 1 and a free ternary suffix” gives
`F_l=1+x(1+P+...+P^(l−1))=(P^l+x)/(1+x).`
In particular `F_l= P F_(l−1)−x²` and the degree is 2l−1. Reflection gives `x^(2l−1) F_l(1/x)−F_l(x)=(x^(2l−1)−x)/(1+x)`. Thus if f_l(h) is the coefficient, the middle pair differs by `f_l(l)−f_l(l−1)=(-1)^(l−1)` and sums to T_l.

For completeness the middle pair contains the unique maximum. l=3 and 4 are direct. For l>=5, induct on strict increase through h=l−1 and strict decrease from h=l onward. The three-term recurrence makes the consecutive difference at h
`f_(l−1)(h)−f_(l−1)(h−3)−[h=2]+[h=3]`,
with out-of-range coefficients zero. On 1<=h<=l−2 it is positive by the previous increasing side (the small corrections at 2 and 3 are immediate). At h=l−1 the prior centers are at l−2 and l−1 and differ by only one, while two strict increments separate l−4 from l−2. At h=l+1 use the analogous two strict decrements from l−1 to l+1. At h>=l+2 through 2l−1 the prior decreasing side gives a strict negative. Thus comparison of the middle pair selects the stated unique span.

## Other registers in the anchored odd sector

With raw odd tail 1+2u (u_i in {0,1,2}), its own left diagonal starts 1+2u_1 and later entries are twice the cap-two diagonal of u. Prepending 2 applies the ordinary left-boundary fold to that list. If an exit first differs from 1, it is 3, because the incoming parity is odd and the next driver is 0, 2 or 4. If this occurs at the initial odd-gap exit, u_1=2. If it occurs later, a 2 first appears in the left diagonal of u: all previous diagonal values must have been zero. Indeed after a left value 1 appears, each subsequent left value is binary because the adjacent driver is at most 2. A leading zero diagonal forces a zero raw prefix by recursively examining the first nonzero raw point, so the first exceptional exit fixes a prefix consisting of zeros followed by 2.

Consequently every nonconstant register in this anchored sector leaves at most l−1 free ternary digits at a pinned sum, giving at most T_(l−1) possibilities. The proven best constant fiber is strictly larger for l>=3: the coefficient at h=l in `1+x*sum_{j<l}P^j` already contains the central contribution T_(l−1) and a positive contribution from P^(l−2).

Across the *whole* {1,2,3,4,5} alphabet, parity fixes the type at each position and the initial exit fixes the first gap. The rest has coefficientwise capacity no larger than P^l, as a type with two choices contributes (1+x) rather than P after removing its minimum. Thus (T_l+1)/2 and T_l are proved lower and upper bounds on the global maximum. The unique best span above is a theorem in the anchored odd sector only; global optimality remains open.

The geometric data kept here are the Ferrers span and the first nonzero ternary mark; the [transport quotient](https://github.com/eliottcassidy2000/math/blob/1fa1a40a3e3bb40cba6d1f73f0ca3d90b2718046/research/shannon-gilbreath-exact-terminal-quotient-span-semiring.md) merges the remaining lifts, while the [cap-two terminal staircase](https://github.com/eliottcassidy2000/math/blob/b6f3e8276bff43cc9ca99ede51eda0dbbc18e6a7/research/hardy-gilbreath-terminal-only-cap-two-exact-suffix.md) supplies a related, but distinct, binary-closure test. These are gap words, not consecutive-prime realizations.

```js
let P=[1n],F=[1n];
function step(A){let B=Array(A.length+2).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<3;j++)B[i+j]+=A[i];return B;}
for(let l=1;l<=100;l++){
 P=step(P);F=step(F);F[2]-=1n;while(F.at(-1)===0n)F.pop();if(l<3)continue;
 const h=l-(l%2===0?1:0);
 if(F[h]!==((P[l]+1n)/2n)||F.some((v,i)=>i!==h&&v>=F[h]))throw Error(String(l));
}
```
