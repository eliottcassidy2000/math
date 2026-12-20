# A two-monomial normal form for the nonzero Frobenius sector

Start from [Littlewood’s integral sector coordinates](https://github.com/eliottcassidy2000/math/blob/f754fcbe32fe56dccaf79f7e81a7f40a51c43830/research/bsd-ordinary-three-divisor-two-integral-sector-normal-forms.md). On the ordinary nonzero étale sector the marker, up to a unit, is U−F−W(T), with W(T)=(1+T)^p−1 and named quotient (U^A,F^C,T^B,p^D). There is a further integral change that replaces the entire binomial stencil with exactly **two monomials**:
```
             U'−F'−(pH+H^p).
```
This holds at every precision, even p=2, and preserves the named powers of all three divisor ideals.

## Normal form without a ramification root

Write W(T)=pT V(T)+T^p, where V(T)∈Z_p[T] and V(0)=1. Because p−1 is a unit, there is a unique unit R(T) with constant term 1 and R(T)^(1−p)=V(T). Recursion on coefficients suffices: the coefficient of the new unknown at each stage is 1−p. Put H=T R(T) and u=R(T)^(−p). Then
```
u(pH+H^p)=pT R(T)^(1−p)+T^p=W(T).
```
The formal parameter H is invertible as a change of coordinates, and T^B and H^B generate the same ideal. Divide U and F by u and flip them into the new coordinates U',F'. Their ideals and all powers are unchanged. The marker differs from the new stencil by a unit, so each individual power has the same image ideal and the same multiplication kernel on the ordinary quotient. No pth root of a ramified parameter is used.

## Exact carry formula

For an exponent j of the last stencil, its least coefficient valuation below order B is exactly
```
m_B(j) = min_(0≤h≤j, j+(p−1)h<B) [ j−h + v_p binomial(j,h) ].
```
The minimum over an empty set is infinity. Rather than expanding W(T)^j, the index h records how many factors used H^p. Distinct h have distinct powers of H, so there is no cancellation. An invertible change of parameter and multiplication by a unit preserve the least valuation of the truncated coefficients, so the formula also gives that quantity for the original W(T). For j≥1, if H₀ is the largest legal h, only h∈[H₀−floor(log_p j),H₀] need be searched: the binomial valuation lies between zero and floor(log_p j), and smaller h cannot beat the last legal choice. For j=0 the value is zero.

Thus the first killing power of the full marker is one more than the largest a+c+j with a<A, c<C and
```
v_p multinomial(a+c+j; a,c,j) + m_B(j) < D.
```
This is now **two carry counts and one named cost**, rather than a carry count plus a polynomial coefficient that might cancel. The first is the multinomial carry count; the second is the ordinary binomial carry count in the two-term stencil. At B≤p the only allowed h is zero for every legal j, giving m_B(j)=j. The zero sector from the original audit stays U−F−T^p and is not replaced by this nonzero normal form.

The earlier [marked diagonal refinement](https://github.com/eliottcassidy2000/math/blob/36e980f9ddbf0317db46a831451df9b9dd7d1a11/research/fermat-bsd-fused-bracket-marked-diagonal-carry.md) retains the factor from the named diagonal; the [wild ramified jet split](https://github.com/eliottcassidy2000/math/blob/e7826d1e56e473b57ad50f9d71a25368244482a8/research/hadamard-bsd-wild-ramified-shortening-packets.md) suggests removing an irrelevant unit without a ramification root; and the [exact binomial carry gap](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md) explains why the final search is a marked valuation problem. This remains an ordinary calculation, not an identification of the Chapter 15 mixed-family maps or its saturated endpoint embeddings.

## Exact replay of the coefficient minima

```js
const val=(p,n)=>{if(n===0n)return Infinity;let v=0;while(n%p===0n){n/=p;v++;}return v;};
let cases=0;
for(const q of [2,3,5,7])for(let B=1;B<=23;B++){
 const p=BigInt(q),C=(n,r)=>{if(r>n||r<0)return 0n;let v=1n;for(let i=1;i<=r;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
 let w=Array(B).fill(0n);for(let t=1;t<B;t++)w[t]=C(q,t);
 let x=Array(B).fill(0n);x[0]=1n;
 for(let k=0;k<B;k++){
  let v=Infinity;
  for(let h=0;h<=k&&k+(q-1)*h<B;h++)v=Math.min(v,k-h+val(p,C(k,h)));
  if(v!==Math.min(...x.map(a=>val(p,a))))throw Error([q,B,k]);
  x=x.map((_,i)=>x.slice(0,i).reduce((a,c,j)=>a+c*w[i-j],0n));cases++;
 }
}
if(cases!==1104)throw Error("replay count");
```
