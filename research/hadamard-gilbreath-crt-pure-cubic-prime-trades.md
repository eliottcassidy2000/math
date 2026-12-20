# Actual shifted-prime trades with a purely cubic score difference

The [third-order common-tail read](https://github.com/eliottcassidy2000/math/blob/28e73fe4372d2822e65fa117de2ddacff3fcc3ea/research/hadamard-gilbreath-crt-mass-marked-third-moment-envelope.md) has a discrete fixture in the three-for-three prime-bank model. Two different genuine prime triples have exactly the same reciprocal mass and exactly the same quadratic moment, yet their CRT scores differ strictly in the cubic term after any shared crossover-range background. This is a different crossing from the [opposed-moment example](https://github.com/eliottcassidy2000/abstract-structures/blob/ea568be34813c1e626c70792bd6c0b527cd85eb8/abstract-concepts/gilbreath-crt-crossed-triple-opposed-moments.md), where both terms are nonzero.

Start with equal-power-sum triples (0,4,5) and (1,2,6). Apply n↦3n+1, giving

    A=(1,13,16),  B=(4,7,19).

Both have sum 30, squared sum 426, and second elementary sum 237. The products are 208 and 532. Let L=27664, their common multiple. Use the weights A/(kL) and B/(kL), so the prime candidates are 27+kL/A_i and 27+kL/B_i. For k=6850 the candidates are the two prime triples

    A: 189498427, 14576827, 11843677
    B:  47374627, 27071227,  9973627.

All six are strictly above the common saturated block. Three other verified scales are 156520, 288530 and 357680. The sorted partial sums cross: B starts with 19>16, but its first two sum to 26<29.

For any common background with products P₁,P₂,P₄ (including a continuation) the exact difference, B minus A, is

    324 · (−4P₁+32P₂−64P₄)/(kL)^3.

This follows by multiplying 1−jx over the three slots: the constant, e₁ and e₂ terms agree. The coefficient in parentheses is strictly positive throughout the crossover background range in the [prior triple comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/ea568be34813c1e626c70792bd6c0b527cd85eb8/abstract-concepts/gilbreath-crt-crossed-triple-opposed-moments.md). Thus the cubic read is necessary even to compare actual shifted-prime prefixes with equal first and second moments. This does not establish that either triple is inside an optimal roster prefix, or that there are two maximizing banks.

```js
const A=[1,13,16],B=[4,7,19],L=27664;
const prime=n=>{
  if(n<3 || n%2===0)throw Error('odd prime expected');
  for(let i=3;i*i<=n;i+=2)if(n%i===0)throw Error('composite '+n);
};
for(const k of [6850,156520,288530,357680]) {
  for(const x of [...A,...B]) { if(L%x)throw Error('denominator');prime(27+k*(L/x)); }
}
for(const w of [A,B])if(w.reduce((s,x)=>s+x,0)!==30||w.reduce((s,x)=>s+x*x,0)!==426)throw Error('moment');
if(B.reduce((s,x)=>s*x,1)-A.reduce((s,x)=>s*x,1)!==324)throw Error('cubic');
```
