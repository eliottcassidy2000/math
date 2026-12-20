# Exact Newton column lifting for an odd-prime scalar contrast

[The second-digit contrast formula](https://github.com/eliottcassidy2000/math/blob/ab1707dcb613e89db06186a31ea399feab3ba90e/research/gauss-witt-newton-odd-phase-second-digit.md) describes each aligned named factor. Distinguish an exact common ratio from ratios that agree only to a finite precision; they give different column guarantees.

For each named factor let R_i be its finite-to-limit ratio. Put u=r+p−1. The cited theorem gives R_i≡R=1−p^u+εp^(u+1) mod p^(u+2), with the same exceptional ε for all factors. The Newton ratio is the product of j named ratios, so it is congruent to R^j modulo p^(u+2), but **that approximation alone does not lift** through all p-adic orders of j: the unknown higher digits of individual ratios need not agree. Here is the exact unconditional range from the known data:
- For v_p(j)≤1, valuation of the column's first difference is exactly u+v_p(j), with leading residue −j/p^v_p(j).
- For v_p(j)≥2, the only guaranteed precision from these hypotheses is u+2. It is sharp for independent ratio data at that precision: change one factor from R to R+p^(u+2). Its effect on the product is a unit times p^(u+2), whereas exact coherent R^j would have valuation u+v_p(j).

In contrast, if all ratios agree to mod p^(u+s+1), the same argument proves the exact first difference for every j with v_p(j)≤s. And for *genuinely equal* ratios the exact result holds for all j: if a unit is 1+p^u z with z≡−1 mod p, any m prime to p multiplies the initial digit by m; successive p-th powers add one valuation and preserve its leading residue by the binomial theorem, since p odd and u≥1. The distinction is between the column representing a power of one factor and a product of separately marked factors. It is the same kind of lost register as equality of separate period counts in the earlier Ferrers and tournament work.

## Third-digit evidence, not a theorem

Exact modular replay on 280 adjacent scalar contrasts suggests the following single additional common digit:
```
R_i ≡ 1−p^u + [p=3,r=1] p^(u+1) + [p=3] p^(u+2)   mod p^(u+3).
```
Seven odd primes through 19, five adjacent pairs, and eight aligned depths were tested. Thus in the sampled cases even the columns with v_p(j)=2 recover their common predicted leading digit when their named factors lie in this sampled comparison family. This is not a proof of the third-digit law for all factors, and gives no arithmetic descent.

```js

const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function log(p,c,K){const Q=p**BigInt(K);return (pow(c,Q,Q*Q)-1n)/Q}
function limit(p,L,K){const Q=p**BigInt(K);let x=0n;for(let i=0;i<K;i++){let y=-L;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}return x}

let n=0;
for(const p of [3n,5n,7n,11n,13n,17n,19n])for(let a=1;a<=5;a++){
 const J=(Number(p)-1)*(a+1)*(a+2)/2+a,K=J+Number(p)+16;
 const A=chart(p,a,8,K+1),B=chart(p,a+1,8,K+1);
 const X=limit(p,log(p,A[a],K),K),Y=limit(p,log(p,B[a+1],K),K),d=Y-X;
 for(let r=1;r<=8;r++){
   const u=r+Number(p)-1;
   const C=1n-p**BigInt(u)+(p===3n?(r===1?p**BigInt(u+1):0n)+p**BigInt(u+2):0n);
   if(v(B[a+1+r]-A[a+r]-C*d,p)<J+u+3)throw Error([p,a,r]);
   n++;
 }
}
if(n!==280)throw Error(n);
```
