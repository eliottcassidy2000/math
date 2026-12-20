# A second odd-prime Witt contrast digit, and the first cancelled Newton columns

Combine [Neményi's Newton/Smith read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3b1f45eadd9210e77eb3f20cd2cfc4acbbf1586e/research/nemenyi-project11-witt-cross-copy-vandermonde-smith.md) with [Euclid's first signed digit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/04657f3e7f00a20841fa2f31bf6beea468aed2cf/research/euclid-project11-witt-odd-cross-copy-first-error-digit.md). This is in the full scalar chart.

For odd p, put m=p−1 and u=r+m. For any two distinct copy exponents a<b let δ be the difference of their limiting scalar tails, and let δ_r be the aligned finite difference. Then
```
δ_r/δ ≡ 1 − p^u + ε p^(u+1)  (mod p^(u+2)),
ε=1 if (p,r)=(3,1), and 0 otherwise.
```
The extra ternary digit is an **omitted first delay**, not a product of first digits.

## Proof

Use [the all-depth quadratic isolation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/169e78bd66b77c4e45cb880b83bc5b7f358fd494/research/gauss-project11-witt-odd-cross-copy-first-correction-all-depths.md), with J=v(δ)=v(ΔL). For adjacent charts its error terms can all be increased from J+r+m+1 to J+r+m+2 except one explicit omitted term. The extension to nonadjacent charts follows by summing the adjacent normalized formulas with common multiplier (or by the strictly increasing J values).

In the pre-pivot ghost expression the first normalized unit is 1 mod p; its p-th power is 1 mod p². Terms of index h≥2 vanish mod p^(m+2). Since 2m≥m+2, taking the logarithm preserves L≡−p^m mod p^(m+2). In the fixed point, v(δ+ΔL)≥J+m² by the normalized powering estimate (the first gain is m(p−1)). Thus the quadratic pivot mismatch is −p^u δ modulo p^(J+u+2). The exponential terms of degree at least three satisfy the improved bound by (k−1)(r+m)−v_p(k!)≥r+m+2. The shared and extra pre-pivot bounds in the all-depth proof improve by at least one: use the quadratic term of (1+m)^(r+h), with worst shared case p=3, r=h=1. For the matched delays, the mixed-difference gain relative to J+j is at least m p^s≥s+m+2; the induced error term gains m(p^s−1)≥s+2. So neither intervenes.

For missing delays s≥r, the gain relative to J is at least m(p^s−1). This is ≥u+2 except at p=3, r=s=1. That chart omits Φ_1(X)=X³/3 in the finite recursion, giving +ΔΦ_1(X) in finite difference minus limiting difference. Its expansion is X²δ+Xδ²+δ³/3. As X≡3² mod 3³ and J≥7, only the first term contributes mod 3^(J+5), as +3⁴δ. This proves the ratio.

## Newton consequence

For column j and any row i≥j, its nonzero normalized Newton entry is a unit and is a product of j normalized named differences. The ratio of finite to limiting entries is therefore 1−j p^u+ε j p^(u+1) mod p^(u+2), since 2u≥u+2. In particular, if p divides j but p² does not, the first difference after cancelling the p^u digit is precisely at **u+1**, with residue −j/p, including the exceptional ternary chart. Columns divisible by p² are indistinguishable through this precision. This calculation keeps the same named endpoints and does not identify an arithmetic mixed-source or absolute-shtuka descent map.

## Modular replay

```js
console.log((()=>{
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function log(p,c,K){const Q=p**BigInt(K);return (pow(c,Q,Q*Q)-1n)/Q}
function limit(p,L,K){const Q=p**BigInt(K);let x=0n;for(let i=0;i<K;i++){let y=-L;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}return x}
let checks=0,sharp=0,records=[];
for(const p of [3n,5n,7n,11n,13n,17n,19n])for(let a=1;a<=5;a++){
 const J=(Number(p)-1)*(a+1)*(a+2)/2+a,R=8,K=J+R+Number(p)+5;
 const A=chart(p,a,R,K+1),B=chart(p,a+1,R,K+1);
 const L=log(p,A[a],K),M=log(p,B[a+1],K),X=limit(p,L,K),Y=limit(p,M,K);
 for(let r=1;r<=R;r++){
   const e=B[a+1+r]-A[a+r]-(Y-X),w=2n*e+p**BigInt(r)*(M*M-L*L);
   if(v(w,p)<J+r+Number(p))throw Error([p,a,r,v(w,p)].toString());checks++;
   const U=r+Number(p)-1,S=p**BigInt(U),d=Y-X; if(v(e+d*S-(p===3n&&r===1?d*p*S:0n),p)<J+U+2)throw Error('second digit');if(v(e,p)!==J+r+Number(p)-1||mod(e/p**BigInt(J+r+Number(p)-1)-(M-L)/p**BigInt(J),p)!==0n)throw Error('digit');sharp++;
 }
 if(a===1)records.push([Number(p),v(L,p),v(B[2]-A[1],p),v(B[3]-A[2]-(Y-X),p)]);
}
return {checks,sharp,records};
})());
```
