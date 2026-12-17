# The 128- and 256-clocks have cubic certificates; characteristic seven has no spectral loss

Use the [odd norm budget at clock 64](https://github.com/eliottcassidy2000/math/blob/f1cf8f80444d22ffddcc51324f5770a157fcbbf2/research/lonely-runner-64-adaptive-cubic-without-small-prime-replay.md). For M a power of two and F a sign polynomial with M coefficients, consider its values at the M primitive 2M-th roots in odd characteristic. The norm bound in that proof gives at most r killed frequencies, where p^r ≤ M^(M/2)/2^(M−1) and r is a multiple of ord_(2M)(p). In addition r<M since F has degree less than M and cannot vanish on all roots. At least half the frequencies surviving is enough for the pointwise singleton-or-cubic certificate, by the half-coset argument and the opposite pair forced by f²=1 in that source.

## A fixed eight-sign test for all dyadic sizes at p=7

For M at least eight, put h=M/8 and Y=X^h. Over F7,
```
Y^8 + 1 = product of (Y²+aY−1), a in {1,3,4,6}.
```
These quadratics are irreducible and their roots have order 16. Each substituted polynomial in X is irreducible: any root is primitive of order 2M, and ord_(2M)(7)=M/4=2h. For this order, 7²−1 has 2-adic valuation four; each further squaring increases the valuation by one, because the intermediate powers are 1 modulo four.

Decimate F by residues modulo h: F=Σ X^j F_j(Y), j=0,…,h−1, with each F_j an eight-sign polynomial. Divisibility by one substituted quadratic would require divisibility of every F_j by that quadratic in Y, since the remainders have disjoint residues modulo h. In fact **not one** eight-sign polynomial vanishes at a primitive sixteenth root in characteristic seven. It suffices to check Y²+Y−1: all primitive sixteenth roots are odd powers of one, and multiplication of exponents by any odd number permutes the eight coefficient positions up to signs, using Y^8=−1. For Y²+Y−1 the signed sums of the first four monomial remainders and the last four are disjoint. Both sets are symmetric under negation. The displayed replay computes each set from just sixteen inputs. This proves no spectral loss at p=7 for every dyadic M≥8, not only at M=128.

## Two larger clocks

At M=64 the budget is 2^129. For p=3,5,11,13 the order is 32, so r<M alone gives r≤32. For p=7 the fixed eight-sign test gives r=0. At p≥17 use 17^33>2^129. Thus every characteristic retains at least 32 frequencies at clock 128.

At M=128 the budget is 2^321. For p=3,5,11,13,19,29 the order is 64, so r≤64. The remaining p<31 are 7 (no loss), 17 (order 16 and 17^80>2^321) and 23 (order 32 and 23^96>2^321). At p≥31 use 31^65>2^321. Thus every odd characteristic retains at least 64 frequencies at clock 256.

This is a finite pointwise adaptive certificate, not a fixed bank or a continuous Lonely Runner result. The typed bridge to a [graded local comparison](https://github.com/eliottcassidy2000/math/blob/cdf0b17c170f4f01f4b4f25d3269d6e924df71a8/research/ramanujan-project03-near-power-carry-pruning-sparse-grid.md) is that a low-residue decomposition into truly independent coefficient blocks lets a fixed small obstruction propagate through arbitrary high grades. No claim is made that a global fixed point follows. Next test: determine other odd characteristics with no loss at every dyadic width from their own stable first block.

## Exact replay

```js
const m7=x=>(x%7+7)%7;
let a=1,b=0, cols=[];
for(let i=0;i<8;i++){cols.push([a,b]);[a,b]=[b,a-b];}
function sums(j){
 const S=new Set();
 for(let mask=0;mask<16;mask++){
  let a=0,b=0;
  for(let i=0;i<4;i++){let s=mask>>i&1?1:-1;a+=s*cols[j+i][0];b+=s*cols[j+i][1];}
  S.add(m7(a)+7*m7(b));
 }
 return S;
}
if([...sums(0)].some(x=>sums(4).has(x)))throw Error("seven");
function ord(p,m){let d=1,a=p%m;while(a!==1){d++;a=a*p%m;}return d;}
for(const [M,P,B] of [[64,[3,5,7,11,13],129],[128,[3,5,7,11,13,17,19,23,29],321]]){
 for(const p of P.filter(p=>p!==7)){
  let d=ord(p,2*M), r=d*(Math.floor(M/(2*d))+1);
  if(r<M && BigInt(p)**BigInt(r)<=2n**BigInt(B))throw Error("budget");
 }
 let p=M===64?17:31;
 if(BigInt(p)**BigInt(M/2+1)<=2n**BigInt(B))throw Error("tail");
}
```
