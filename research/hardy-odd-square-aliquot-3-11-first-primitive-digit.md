# An exact 11-adic digit law on the odd-square aliquot rail

Prompted by the separate meanings of 11 in [the degree-25 equation index](https://github.com/eliottcassidy2000/math/blob/7b5c23dde0e26184093f7db47666515348cd0a11/research/hardy-henriksson-degree-25-orthogonal-clock-and-number-index.md). This is a result about the ordinary aliquot map, not about zeros or Euler coefficients in the preprint.

For n=3^(2a)11^(2b), a≥0, b≥1, let s(n)=σ(n)−n. Then s(n) is even, 3 divides s(n) only on the boundary a=0, and 11 divides s(n) iff a≡2 mod 5. If k=2a+1=5m, there is a unique 11-adic constant M_b such that

    v₁₁(s(n)) = 2 + v₁₁(m−M_b),
    v₁₁(M_b)=2b−2,   M_b/11^(2b−2) ≡ 4 (mod 11).

Thus **the first appearance of 11 already brings 11²**. At the critical valuation v₁₁(m)=2b−2, the normalized residue 4 is the only lane where the two leading terms cancel. More precisely, 11^(2+j) divides s(n) iff m≡M_b mod 11^j on the marked order-five rail. For b=1 the first deeper lane is m≡4 mod 11, equivalently a≡37 mod 55. The unmarked observation simply “11 divides the aliquot sum” cannot see this.

## Proof

Since n is an odd square, its divisor sum is odd. Modulo 3, σ(3^(2a))=1 and σ(11^(2b))=1, so the aliquot sum is 1 modulo 3 when a≥1. On the boundary a=0, n≡1 and it is 0 modulo 3.

Put B=11^(2b) and Q=(11B−1)/10. Then
`s(n)=Q(3^k−1)/2−B 3^(k−1)`.
The multiplicative order of 3 mod 11 is five. If 5∤k the first term is a unit and the second term is divisible by 11. If k=5m, write c=243=1+2·11². Multiplying the expression by 6 gives
`(3Q−2B)c^m−3Q`.
The ratio 3Q/(3Q−2B) lies in 1+11^(2b)ℤ₁₁ with valuation 2b for its difference from 1. The standard odd-prime lifting formula v₁₁(c^h−1)=2+v₁₁(h) for nonzero integers h gives a unique exponent M_b at every finite 11-adic precision, hence a compatible 11-adic limit. Its valuation is 2b−2. Comparing the first terms of c^(11^(2b−2)u) and the ratio gives 2u≡2/3 mod 11, hence u≡4. The same lifting formula, or the finite residue comparison at every precision, gives the stated distance law.

The [primitive-cube conductor archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/primitive_cube_tournament_grh_20261208.md) similarly keeps a prime digit layer separate from its coarser residue. Here the transfer is the exact marked child layer in a concrete divisor sum, not a GRH bound or an identification with its character projector.

## Exact replay

```javascript
const p=11n;
function v(x){if(x===0n)return Infinity;let j=0;for(;x%p===0n;x/=p)j++;return j}
function pow(x,n,q){let y=1n;for(;n;n>>=1n,x=x*x%q)if(n&1n)y=y*x%q;return y}
function root(b,k){
 const B=p**BigInt(2*b),Q=(p*B-1n)/10n
 let r=0n,q=1n;
 for(let j=0;j<k;j++){
  const w=q*p**3n;
  let roots=[];
  for(let s=0n;s<p;s++){const n=r+s*q;if(((3n*Q-2n*B)*pow(243n,n,w)-3n*Q)%w===0n)roots.push(n)}
  if(roots.length!==1)throw Error('not unique')
  r=roots[0];q*=p
 }
 return r
}
let rows=[],cases=0;
for(let b=1;b<=8;b++){
 let B=p**BigInt(2*b),Q=(p*B-1n)/10n,r=root(b,18);
 for(let a=0;a<=600;a++){
  const n=3n**BigInt(2*a),s=Q*(3n*n-1n)/2n-n*B,k=2*a+1;
  if(v(s)!==(k%5?0:2+v(BigInt(k/5)-r)))throw Error([a,b])
  cases++
 }
 if(b<=5)rows.push([b,root(b,2*b+1).toString()]);
}
return {cases,rows}
```
