# Odd Witt Newton columns: a universal carry window through v_p(j)=p−1

This extends [Gauss's second-digit result](https://github.com/eliottcassidy2000/math/blob/ab1707dcb613e89db06186a31ea399feab3ba90e/research/gauss-witt-newton-odd-phase-second-digit.md) and [Euclid's signed contrast](https://github.com/eliottcassidy2000/absolute-shtuka/blob/04657f3e7f00a20841fa2f31bf6beea468aed2cf/research/euclid-project11-witt-odd-cross-copy-first-error-digit.md). This is full scalar-chart arithmetic, not global descent.

For p≥5 let e=p−1, u=r+e, δ=x(b)−x(a) for distinct copy counts. Uniformly in a,b and r≥1,

    (C_r(b)−C_r(a))/δ ≡ 1−p^u−p^(u+e)/2  (mod p^(u+e+1)).

Thus for a nonzero normalized Newton entry in column j with 0≤v_p(j)≤e, the ratio of the finite to limiting entry first differs from 1 at u+v_p(j), with signed digit −j/p^v_p(j) mod p. In particular this covers j=p², p³ and through p^(p−1). The extra half-pivot at u+e does not interfere when p divides j, because its coefficient is common to all factors.

## Proof

Use Euclid's notation, J=v_p(δ), and first compare adjacent charts. The pivot satisfies c_a=1−p^e modulo p^(2e+1): the first pre-pivot unit is 1 mod p^(2e), while all longer terms cost more. Thus ℓ(a)=−p^e−p^(2e)/2 modulo p^(2e+1). The limit equation gives Δℓ≡−δ modulo p^(J+e+1), since each nonlinear contrast gains e(p^s−1) by lifting on units. Hence the quadratic term in the pivot error contributes −(p^u+p^(u+e)/2)δ modulo p^(J+u+e+1). Higher degrees gain (k−2)(r+e)−v_p(k!)≥e+1 relative to J+u for k≥3 (for k=3 the factorial is a unit; for k≥4 apply Legendre).

The shared and unpaired pre-pivot terms in the signed-contrast proof all clear J+r+e by at least e+1; substituting h=r=1 into the shared bound gives p²−2p, and for the unpaired bound use h=a+1≥2 and p^(h+1)≥1+(h+1)e+binom(h+1,2)e² at r=1, then monotonicity in r. A matched delay s gains e(p^s−1)−s≥s+e+1 on the contrast error, so the earlier signed-contrast bound suffices without a new induction. The mixed difference has valuation at least J+r+e p^s−2s≥J+u+e+1. An omitted s≥r costs J+e(p^s−1)≥J+u+e+1. This proves the congruence for neighbors and telescoping proves it for arbitrary pairs, since the J of each link is at least that of the full contrast.

A normalized Newton entry is a product of j normalized node differences. All two-factor products of deviations are divisible by p^(2u), which vanishes at the cutoff. The first two terms are therefore −j p^u−j p^(u+e)/2. For 1≤v_p(j)≤e the second term vanishes, while the first survives. For p∤j the first digit is immediate.

## Exact replay

336 scalar contrasts and 40 Newton entries with p dividing the column, including p=5,7,11. The larger-column range is proved algebraically; the replay does not instantiate p^(p−1) nodes. Ghost and limit routines follow [the aligned-tail replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/96dba020702cfefc1c3b37bf6673d6368833abd3/research/heraclitus-project11-witt-aligned-tail-cross-copy-isometry.md).

```js
console.log((()=>{
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){n++;a/=p}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function limit(p,c,K){const Q=p**BigInt(K),R=p**BigInt(K+2), ell=mod((1n-pow(c,R,Q*R))/R,Q);let x=0n;
 for(let i=0;i<K;i++){let y=ell;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}
 return x;
}
let checks=0,products=0;for(const p of [5n,7n,11n]){const R=8,K=(Number(p)-1)*120+45, data=[];for(let a=1;a<=15;a++){const A=chart(p,a,R,K);data.push([A,limit(p,A[a],K)]);}for(let r=1;r<=R;r++){const u=BigInt(r)+p-1n,Q=p**(u+p), z=mod(1n-p**u-((p+1n)/2n)*p**(u+p-1n),Q);let prod=1n;const [B,Y]=data[14];for(let i=0;i<14;i++){const [A,X]=data[i],d=Y-X,J=BigInt(v(d,p)),w=p**J,f=(B[15+r]-A[i+1+r])/w,g=d/w;if(mod(f-z*g,Q)!==0n)throw Error([p,r,i]);prod=mod(prod*f*pow(mod(g,Q),Q-Q/p-1n,Q),Q);checks++;if(BigInt(i+1)%p===0n){if(mod(prod-1n+BigInt(i+1)*p**u,Q)!==0n)throw Error('column');products++;}}}}return {checks,products};})());
```
