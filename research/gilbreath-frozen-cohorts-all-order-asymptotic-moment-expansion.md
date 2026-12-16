# The frozen Gilbreath cohorts have an all-order clean-tail expansion

The [first asymptotic correction](https://github.com/eliottcassidy2000/math/blob/3f4e8cfdcaae1cccffa472f1fbb22753763a0e46/research/gilbreath-frozen-cohorts-asymptotic-deficit-constant.md) comes from the mean count at 359. The next corrections are not obtained by replacing the tail with independent deletion: each factorial moment has a different limiting clean-prime factor. For the 0-hit versus 1-hit cohorts, the normalized completion ratio is
```
(48,550,776 / 23,055,816)
  × (1 − 0.91871530 u − 0.006135 u² − 0.005555 u³ + O(u⁴)).
```
Here u is the exact single-site survival beyond 359 and the displayed decimal coefficients are rounded. The formula below defines the exact coefficients. In particular, the quadratic term is small but not zero.

## The complete expansion and the first distinguishing moment

Set a_p=p−12, and define
```
u = ∏_(359<p≤X) (1−1/a_p),
K_j = ∏_(p>359) (1−j/a_p)/(1−1/a_p)^j.
```
For fixed j≤11, K_j is positive: each factor differs from 1 by O_j(p⁻²). The partial product differs from K_j by O_j(1/X). If m_j is the normalized incoming factorial moment E[binom(Z,j)], the finite probability of complete clearance is exactly the inclusion–exclusion sum
```
Σ_(j=0)^11 (−1)^j m_j u^j K_j(X).
```
Consequently its asymptotic expansion to *any fixed order* is the polynomial using the limiting K_j, padded by zeros past degree 11. To justify passing from an O(1/X) coefficient error to arbitrary fixed order in u, choose a fixed prime wheel W so that φ(W)/W<ε. Beyond W's largest prime, the primes lie in those allowed residue classes. Summing reciprocals over all positive integers in those classes is at most ε log X + O_W(1); the discarded log-expansion error is summable. Thus u≫_ε X^(−ε) for every ε>0. In particular 1/X is smaller than any fixed power of u. Also u→0 by divergence of the reciprocal-prime sum.

If two normalized frozen prefixes have the same factorial moments through order j−1 but differ at j, the sign of their late clearance difference is exactly the sign of (−1)^j times that first moment difference. The amplitude is K_j u^j. Unlike an early crossover, this late sign requires no replay of the tail primes and is unchanged by shared lower-order moments. For the cohort-count ratio multiply the probability ratio by the frozen size ratio; divide the two polynomials as formal series.

For the numbers above write μ,s,t for the first three binomial factorial moments. The r₁,r₂,r₃ coefficients of the normalized 0-hit/1-hit ratio obey
```
r₁ = μ₁ − μ₀
r₂ = K₂ (s₀−s₁) + μ₁ r₁
r₃ = −K₃ (t₀−t₁) + μ₁ r₂ − K₂ s₁ r₁ .
```
The two per-prime factors are 1−1/(p−13)² and 1−3/(p−13)²−2/(p−13)³. Truncating at two million contributes less than 5.1·10⁻⁷ and 1.6·10⁻⁶ respectively by comparison with sums over all integers. The reported six-place scales are approximate; these loose tail bounds alone suffice for the negative signs. The prefix calculation below uses exact integer weights from the [crossover replay](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md).

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365],P=[],X=2000000,V=new Uint8Array(X+1);
for(let p=2;p<=X;p++)if(!V[p]){P.push(p);for(let j=p*p;j<=X;j+=p)V[j]=1;}
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}
let J=W.map(v=>{const s=v.reduce((x,y)=>x+y,0n);return [1,2,3].map(k=>Number(v.reduce((x,y,j)=>x+y*BigInt(k===1?j:k===2?j*(j-1)/2:j*(j-1)*(j-2)/6),0n))/Number(s));});
let k2=1,k3=1;for(const p of P)if(p>359){let b=p-13;k2*=1-1/b**2;k3*=1-3/b**2-2/b**3;}
const [g,h]=J;
const r1=h[0]-g[0],r2=(g[1]-h[1])*k2+h[0]*r1,r3=-(g[2]-h[2])*k3+h[0]*r2-h[1]*k2*r1;
console.log({J,k2,k3,r1,r2,r3});
```

This asymptotic compares counts of CRT completions, not actual prime packets.
