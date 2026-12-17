# Compress the linked Collatz veto by the exact square-shadow period

The [width-84 exclusion](https://github.com/eliottcassidy2000/math/blob/ae4227277fa7582e6ea14ce6de24b3dcdb4bf306/research/heraclitus_collatz_third_square_join_exclusion_84_whole_initial_ascent.md) uses the norm-one algebra clock p−(6/p) in its final linked bank. The exact square-shadow clock reduces the total slots in one sweep through primes 5 to 30,000 from 45,675,886 to 16,278,814 (2.81-fold before early stopping). This is an equivalent verifier, not a new inverse-length exclusion.

Write U=5+2√6, S=1+√6, and x_e+y_e√6=S U^e. Put V=U². Then 24 y_e²=S²V^e+Sbar²V^(−e)−2 S Sbar. For p≥7 the least period modulo p^a is exactly ord(V mod p^a): subtract the two expressions before and after a proposed period shift, at e=0 and e=1. The resulting 2×2 coefficient determinant is ±(V−V^(-1))=±40√6, a unit, and S is a unit (norm −5). Thus both coefficients of the shifted difference vanish, forcing the proposed shift to be a multiple of ord(V). The converse is immediate. At p=5 the algebra splits and on one factor S vanishes and Sbar is a unit; the one surviving exponential proves the same formula mod 5. For p≥7 at higher precision the period grows by a factor p per precision digit after the first nonzero coefficient of V^ord(V mod p)−1, by the binomial theorem.

The exact modification preserves the linked exponent: if the three marked clocks prescribe one compatible class e≡r mod M, a passing local slot e₀ can serve it exactly when e₀≡r mod gcd(M,ord(V)). Replace the old period both in the enumeration and in the gcd, retaining compatibility among the three original clocks. This is an equality of integer exponent sets, also valid under a multi-prime intersection. The order of U itself gives 26,770,075 slots; the remaining reduction is specifically from squaring the observed coordinate. In particular the decisive prime 13121 now uses 6561 slots instead of 13122, and 163 uses 27 rather than 162.

## Exact period replay

```js
const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
const mul=(a,b,p)=>[(a[0]*b[0]+6*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p];
function one(e,p){let x=[5,2],a=[1,0];
  for(;e;e>>=1,x=mul(x,x,p))if(e&1)a=mul(a,x,p);
  return a[0]===1&&a[1]===0;
}
const sums=[0,0,0];let changed=0;
for(let p=5;p<=N;p++)if(P[p]){
  let a=6%p,b=(p-1)/2,z=1;for(;b;b>>=1,a=a*a%p)if(b&1)z=z*a%p;
  let d=p+(z===1?-1:1),n=d,t=d;
  for(let q=2;q*q<=t;q++)if(t%q===0){
    while(t%q===0)t/=q;
    while(n%q===0&&one(n/q,p))n/=q;
  }
  if(t>1)while(n%t===0&&one(n/t,p))n/=t;
  let c=n/(n%2?1:2);
  sums[0]+=d;sums[1]+=n;sums[2]+=c;changed+=c!==d;
}
if(String(sums)!=="45675886,26770075,16278814"||changed!==3243)throw Error("period audit");
```
