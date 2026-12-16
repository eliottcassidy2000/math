# Short-gap-one four-hole probes: an exact all-degree divisibility law

For holes {a,a+1,a+z,a+z+1}, with a and z even, the minimum-price frozen probe can cancel through degree d≥6 on some sufficiently wide dyadic board **if and only if**
```
v₂(z) ≥ 3e + v₂(e!) − 1 = 4e − s₂(e) − 1,
e = 2 floor((d−4)/2).
```
Here s₂ is binary digit sum. The exact threshold stays the same from each even cancellation degree to the next odd one. In particular, degrees 8 and 9 require 2¹⁴|z; degrees 10 and 11 require 2²¹|z. This is for the named shape and even translation, not a minimum-width formula. The [nonic width exclusion](https://github.com/eliottcassidy2000/math/blob/f8f6c0eb9c41ee7df2bddd36e7e152e6e8b4146c/research/littlewood-gilbreath-four-hole-nonic-exclusion-through-2097152.md) remains a separate finite question. The new law also proves that four holes do not bound the achievable virtual cancellation degree when board width can grow.

## Translating the two fully missing pairs

Write W=X⁸, u=W−1, n=z/2, and take a=0, since translation by a=2h multiplies the local jet by the integer unit W^h. Both blocked pairs are entirely missing and there are no lone partners. In the local-row notation of the cited replay, their baseline contribution divided by 2(X−1)(X⁴−1) is −(1+W^n)/2. The signed holes contribute
```
−(1+X)(1−X⁴)(1−X^(4z)) / [2(X−1)(X⁴−1)].
```
Thus the local jet to degree d−4 is
```
−(1+W^n)/2 + G(u) (1−W^n)/u,
G(u) = (1+X)(1+X+…+X⁷)/2 = 1+u/2+Σ_{m=1}^7 (1+u)^(m/8).
```
The dyadic full-bank term is integral through that degree for every sufficiently wide board: its kth coefficient is binom(b,k+1)/2 for a dyadic pair-slot count b>k+1. Hence the only issue is local integrality. All displayed coefficients are integral locally away from 2, since binomial polynomials take p-adic integer values on p-adic integers.

## The even digit is sharp; the next odd digit cancels its denominator

Write g_j=[u^j]G. The first two coefficients are integers. For j≥2 the numerator over 8^j j! is Σ_{m=1}^7 Π_{i=0}^{j−1}(m−8i).
* For even j the numerator is 4 mod 8: the four odd terms each give 1; the three even terms sum to zero mod 8 (also for j=2). Thus v₂(g_j)=2−3j−v₂(j!).
* For odd j≥3, pairing m with 8−m writes the numerator as −8j times the sum of the three products of length j−1 at m=1,2,3 and half the product at m=4. The inner sum is 2 mod 4. Thus v₂(g_j)=4−3j−v₂(j!).

Let K=v₂(n) and L=3e+v₂(e!)−2. The coefficient in degree e from −n g_e has valuation K−L. For every i≥2 the other product term uses binom(n,i)g_(e+1−i), with v₂(binom(n,i))≥K−v₂(i) by the elementary n/i identity. Each such term has strictly higher valuation than K−L: even using the weaker bound v₂(g_j)≥−3j−v₂(j!), the margin is at least 3(i−1)−v₂(i)−2 plus the factorial-valuation difference, strictly positive also at i=2 since e is even. The separate half-binomial baseline cannot cancel an obstruction of valuation ≤−2. When K=L−1, that baseline is already integral, because K>v₂(e). This proves necessity.

For K≥L the same bounds make every coefficient through degree e integral. In degree e+1 the only possible half-integral contributions are the two terms with i=1,2. If K=L, both have valuation −1: the change in the g valuation is exactly one and v₂(binom(n,2))=K−1. Their sum is integral, since both have odd numerators at that single power-of-two denominator. All i≥3 terms and the baseline are integral. If K>L everything is integral separately. This proves sufficiency at the jet level for both degrees.

## Lift to an actual frozen row at some width

Apply the [disjoint Newton-jet repair](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) with neutral blocks of length 2^(d−3) rather than 32: their Thue–Morse orientation vanishes through jet degree d−4. Each block can be reoriented to give a selected slot either sign when needed. In every grade use separated power-of-two and power-of-three difference stencils; their leading coefficients are coprime. Place copies in disjoint new blocks, use Bézout, and repair from degree zero upward. The construction is finite at each prescribed degree, uses distinct physical slots, keeps exactly the named four holes, and can be padded to a dyadic width. No actual prime-gap tape is asserted.

## Independent coefficient replay

The replay below computes the finite Taylor quotient directly in X−1, with BigInt, and checks both sides of the exact threshold for odd multipliers 1,3,7 through e=26.
```js
const jet = (r,z)=>{
 const E=[0n,z/2n],H=[0n,1n,z,z+1n],terms=[];
 for(const j of E)terms.push([8n*j+5n,-1n],[8n*j+4n,1n],[8n*j+1n,1n],[8n*j,-1n]);
 H.forEach((i,k)=>{const s=[1n,-1n,-1n,1n][k];terms.push([4n*i,-s],[4n*i+1n,-s])});
 const L=r+3,d=Array(L).fill(0n), ff=[0n,8n,28n,56n,70n,56n,28n,8n];
 for(const [e,s] of terms){let a=1n;for(let k=0;k<L;k++){d[k]+=s*a;a=a*(e-BigInt(k))/BigInt(k+1);}}
 let p=Array.from({length:L},(_,i)=>[0n,0n,8n,12n,8n,2n][i]??0n);
 for(let i=0;i<=r;i++){
  if(d[i+2]%p[i+2])return i;
  const c=d[i+2]/p[i+2];
  for(let j=i+2;j<L;j++)d[j]-=c*p[j];
  p=Array.from({length:L},(_,j)=>p.slice(0,j).reduce((s,v,k)=>s+v*(ff[j-k]??0n),0n));
 }
 return r+1
};
function valuationFactorial(n){let s=0;while(n>1){n>>=1;s+=n;}return s;}
for(let e=2;e<=26;e+=2){
 const E=3*e+valuationFactorial(e)-1;
 for(const m of [1n,3n,7n])for(const k of [E-2,E-1,E,E+1])
  if((jet(e+1,m<<BigInt(k))===e+2)!==(k>=E))throw Error([e,k,String(m)]);
}
```
