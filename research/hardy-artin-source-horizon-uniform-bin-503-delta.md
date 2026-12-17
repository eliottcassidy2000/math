# The source horizon lowers the uniform Artin bin estimate to 503Δ

The [582Δ derivation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1abfde007708ddeaaaa114b7ae550f4dab8a8880/research/artin-uniform-bin-582-delta-shared-budget.md) uses only u≥1 when maximizing the scalar sum. The pinned source also requires T≥4 log(1+1/ε); thus `u≥max(1,8ε log(1+1/ε))`. This relation and an exact one-variable certificate give an envelope-sum factor **367/200** and an assembled constant **503Δ** on the original uniform grid.

Use A,u,λ,L,D,H as in that derivation and E=ε exp(−u/2)≤5ε/8. Its displayed upper bound for ΔΣf, in the part proportional to A divided by `A(u²λ+u)`, is at most
`1/2 + [L−3/8 + L/(4u) + E·(9/8+(9L/4+2)/u)]/(uλ+1)`,
using Δ≤1/4. Replace E by 5ε/8, then use the source lower bound on u: the numerator decreases and denominator increases. The terms proportional to δ and 1 are at most `(1+1/4+(9/4)(5/64))u(δT+1) ≤ (367/200)(δu²M+u)`.

For ε≤1/128, use u≥1, L<λ+7/5, λ≥log65>4, and E≤5/1024. The numerator is at most 1.27λ+1.42, strictly below `(267/200)(λ+1)`. On [1/128,1/8], partition into 960 rational intervals of length 1/8192. Use the left endpoint for the u lower bound and the L upper bound, and the right endpoint for the λ lower bound and the E upper bound. The relevant functions are monotone by differentiation, including ε log(1+1/ε). The certificate below verifies every interval using rational comparisons.

For assembly retain the [microcell coefficient 640 and shared weight factor q<427/1000](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d1dbe259d9b2255cd04e18c9d4d444ec28dabdb/research/artin-uniform-bin-736-delta-source-constant.md). The coefficients after the normalization and remainder estimates satisfy `640·(367/200)q+(25/4)q²<503` and `320q<503`. The result concerns the pinned arithmetic-grid inequality, not an adaptive grid, a new prime estimate, or a checked Lean patch.

## Exact certificate

Reduce logs to [1,2] plus multiples of log2. If z=(x−1)/(x+1)≤1/3, the tail after the first 12 terms of `log x=2Σ z^(2k+1)/(2k+1)` is below 10⁻⁹. The 12 integer floors together lose less than 12 such units; the upper endpoint adds 13. Floating point is used only in the diagnostic print.

```js

const S=1000000000n;
function ln12(p,q){
 const a=p-q,b=p+q;let x=0n;
 for(let j=0;j<12;j++){const k=BigInt(2*j+1);x+=2n*S*a**k/(k*b**k);}
 return [x,x+13n];
}
function logI(p,q){
 let k=0n;while(p>=2n*q){q*=2n;k++;}
 const [l,h]=ln12(p,q),[l2,h2]=ln12(2n,1n);
 return [l+k*l2,h+k*h2];
}
const f=(a,b=1n)=>[a,b],add=([a,b],[c,d])=>f(a*d+b*c,b*d),mul=([a,b],[c,d])=>f(a*c,b*d),dv=([a,b],[c,d])=>f(a*d,b*c),lt=([a,b],[c,d])=>a*d<c*b;
let worst=0,idx=0;
for(let i=64n;i<1024n;i++){
 const D=8192n,uRaw=8n*i*logI(D+i,i)[0]/D;
 const u=f(uRaw>S?uRaw:S,S),L=f(logI(2n*D,i)[1],S),lam=f(logI(D+2n*(i+1n),2n*(i+1n))[0],S);
 const E=f(5n*(i+1n),8n*D),inv=dv(f(1n),u);
 const top=add(add(add(L,f(-3n,8n)),mul(mul(f(1n,4n),L),inv)),mul(E,add(f(9n,8n),mul(add(mul(f(9n,4n),L),f(2n)),inv))));
 const bottom=add(mul(u,lam),f(1n));
 if(!lt(top,mul(f(267n,200n),bottom)))throw Error(String(i));
 const [a,b]=dv(top,bottom);let value=.5+Number(a)/Number(b);if(value>worst){worst=value;idx=Number(i);}
}
console.log(worst,idx);
```
