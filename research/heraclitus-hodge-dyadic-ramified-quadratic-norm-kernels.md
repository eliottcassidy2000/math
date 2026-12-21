# The full dyadic quadratic norm kernel distinguishes equal Galois displacement groups

The [all-slope conjugation calculation](https://github.com/eliottcassidy2000/math/blob/6dc9f6cd1be4fb76a666681fb843ae2caa734a85/research/riemann-crossed-dyadic-all-slope-quadratic-displacement.md) shows that i and sqrt(3) have the same fixed groups and displacement groups at every slope. The [marked norm-image calculation](https://github.com/eliottcassidy2000/math/blob/b56b01655f67c2894dd09d25ac60ce73df4884f8/research/cauchy-hodge-ramified-quadratic-conjugation-and-norm-all-fields.md) gives the same norm image and both Tate quotient groups for them as well. The full kernel of the *actual norm homomorphism*, before dividing by displacement, still distinguishes them.

For e≥3, in the quadratic factor Q_e=(O/2^e O)^× of the partial relative unit group, set N(u)=u·bar(u). Then
```
Q_2(i):                    ker N = C2 × C4 × C_(2^(e−2))
Q_2(sqrt(3)):              ker N = C2² × C_(2^(e−1))
r²=d, v2(d)=1:             ker N = C2² × C_(2^(e−1)).
```
The independent rational factor of the partial coefficient order is not included here. At e=3 the first two kernels have the same abstract group; at e=4 they are C2×C4² and C2²×C8.

## Generators and proof

The norm-image size is 2^(e−2) in each ramified type, so the kernel has order 2^(e+1). Let h=1+2^(e−1), an independent candidate rational norm-one digit, and let δ(v)=bar(v)/v. For a unit written a+br with v₂(a−1)>v₂(b)≥1, squaring raises the b-valuation exactly by one and preserves strict inequality in the rational deviation. In fact the new b is 2ab, and the new rational deviation is 2(a−1)+(a−1)²+d b²; strictness follows either if v₂(b)≥2 or if d is even. Odd powers preserve the first nonzero b-digit. Thus any nontrivial power in the indicated shallow cyclic subgroup keeps a nonzero b-coefficient modulo 2^e.

* If d is even of valuation one, δ(1+r) starts with b-valuation one and strictly deeper rational deviation. Its order is 2^(e−1) and it meets the scalar subgroup trivially. Adjoin the independent signs −1 and h.
* For i, δ(1+2i) starts with b-valuation two. Its order is 2^(e−2). The four powers of i have trivial intersection with it, since the δ group is 1 modulo 4. The rational part of their product is only ±1, so h adds an independent order-two digit.
* For sqrt(3), put ω=2+r, with norm exactly 1. Its negative square is −ω²=−7−4r, with b-valuation two and rational deviation valuation three, so has order 2^(e−2). Thus ω² has order 2^(e−2) for e≥3, using the independent sign, and ω has order 2^(e−1). Odd powers of ω have odd b. An even power ω^(2j) is rational only if j is a multiple of 2^(e−2), which is even; that value is 1, not a nontrivial scalar. Thus adjoin −1 and h independently.

Each exhibited product has the full kernel order. The fact that both Tate quotients can agree is compatible with the distinction: their construction discards the extension structure inside this kernel. This is a coefficient-order invariant, not a geometric recombination theorem.

## Finite replay

```js
for(let e=2;e<=8;e++)for(let d of [-1,3,2,6,10,14]){
 const m=2**e,mod=x=>(x%m+m)%m;
 const norms=new Set();for(let a=0;a<m;a++)for(let b=0;b<m;b++){
  const n=mod(a*a-d*b*b);if(n&1)norms.add(n);
 }
 const test=n=>d%2!==0?n%4===1:e===2?true:[1,mod(1-d)%8].includes(n%8);
 const wish=Array.from({length:m/2},(_,i)=>2*i+1).filter(test);
 if(norms.size!==wish.length||wish.some(a=>!norms.has(a)))throw Error([e,d]);
}
for(let e=3;e<=7;e++)for(let d of [-1,3,2,6,10,14]){
 const m=2**e,mod=n=>(n%m+m)%m;
 const mul=([a,b],[c,z])=>[mod(a*c+d*b*z),mod(a*z+b*c)];
 const order=u=>{let n=1;while(u[0]!==1||u[1]!==0){u=mul(u,u);n*=2;if(n>2**e)throw Error("ord");}return n;};
 const type=d===-1?[2,4,2**(e-2)]:[2,2,2**(e-1)];
 for(let k=0;k<e;k++){
  let observed=0;for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(mod(a*a-d*b*b)===1&&order([a,b])<=2**k)observed++;
  const expected=type.reduce((n,s)=>n*Math.min(s,2**k),1);
  if(observed!==expected)throw Error([e,d,k,observed,expected]);
 }
}
```
