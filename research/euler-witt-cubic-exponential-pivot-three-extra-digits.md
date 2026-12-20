# A cubic-pivot prediction three digits past the odd Witt window

[The uniform carry window](https://github.com/eliottcassidy2000/math/blob/47183fb60434177d7cb189b2af28cf89ad2258e9/research/hadamard-witt-odd-newton-multiple-carry-window.md) proves the scalar ratio 1−p^u−p^(u+e)/2 modulo p^(u+e+1), with e=p−1 and u=r+e. Testing three further places suggests the next common term is **+p^(2u)/2**. In explicit form the candidate is

    (C_r(b)−C_r(a))/(X(b)−X(a))
      ≡ 1−p^u−p^(u+e)/2+p^(2u)/2  (mod p^(u+e+4)),  p≥5.

This is computational evidence, not an all-depth theorem: 576 exact adjacent contrasts, p=5,7,11,13,17,19, a=1,…,8 and r=1,…,12, all satisfy the displayed congruence. The new term is visible at r=1,2,3 and outside the cutoff at later depths.

The explanatory candidate is the cubic term of the normalized exponential forcing: the p^r scale in its exponent supplies p^(2r) ΔL³/6, and L≈−p^e, ΔL≈−ΔX make this approximately +p^(2u) ΔX/2 in the finite-minus-limit contrast. This isolates the place to audit next: sharpen the bounds on delay terms, unmatched ghost terms, and the pivot logarithm through this extra three-place window. The proof of the previous window cannot simply be extended by multiplying scalar ratios: at this precision cross-products of first digits may no longer vanish in the Newton column. In particular a genuine common ratio at this precision would imply an additional three powers of p in the **column carry range**, by [the finite-precision product criterion](https://github.com/eliottcassidy2000/math/blob/1ab645036ac0b8a98b95d5939c8922b76aae8721/research/euler-witt-newton-column-lifting-and-third-digit.md), but that column statement stays conditional.

```js

const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function log(p,c,K){const Q=p**BigInt(K);return (pow(c,Q,Q*Q)-1n)/Q}
function limit(p,L,K){const Q=p**BigInt(K);let x=0n;for(let i=0;i<K;i++){let y=-L;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}return x}

let n=0;
for(const p of [5n,7n,11n,13n,17n,19n])for(let a=1;a<9;a++){
 const e=Number(p)-1,J=e*(a+1)*(a+2)/2+a,K=J+3*Number(p)+25;
 const A=chart(p,a,12,K+1),B=chart(p,a+1,12,K+1);
 const X=limit(p,log(p,A[a],K),K),Y=limit(p,log(p,B[a+1],K),K),d=Y-X;
 const half=(p**BigInt(e+4)+1n)/2n;
 for(let r=1;r<=12;r++){
  const u=r+e;
  const err=B[a+1+r]-A[a+r]-d+
    d*p**BigInt(u)+d*p**BigInt(u+e)*half-d*p**BigInt(2*u)*half;
  if(v(err,p)<J+u+e+4)throw Error([p,a,r]);
  n++;
 }
}
if(n!==576)throw Error(n);
```
This comparison concerns the scalar chart and does not supply global absolute-shtuka descent.
