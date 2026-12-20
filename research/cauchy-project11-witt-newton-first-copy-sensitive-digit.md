# The first copy-sensitive digit of the odd Witt Newton ratio

Extend [Hadamard's common carry window](https://github.com/eliottcassidy2000/math/blob/47183fb60434177d7cb189b2af28cf89ad2258e9/research/hadamard-witt-odd-newton-multiple-carry-window.md) and [Neményi's shallow exponential window](https://github.com/eliottcassidy2000/absolute-shtuka/blob/94f840a4a9eceebd960f5a7858937ee55531674a/research/nemenyi-project11-witt-newton-finite-exponential-window.md). For p>=5, put e=p-1, u=r+e, T=r+3e+1. Write R_r(a,b) for the finite aligned contrast divided by the limiting contrast between p^a and p^b, with 1<=a<b and r>=1. Then, at every aligned depth,
```
R_r(a,b) = (1-p^e)^(p^r) [1 + p^T (1 - 1[a=1]/2)] mod p^(T+1).
```
This doubles the universal raw carry window: a normalized Newton column of degree j has its first raw change at u+v_p(j) with leading digit -j/p^v_p(j) for v_p(j)<=2e. The next digit now distinguishes whether the p-copy anchor was used.

## Proof of the scalar digit

Use the [aligned recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/96dba020702cfefc1c3b37bf6673d6368833abd3/research/heraclitus-project11-witt-aligned-tail-cross-copy-isometry.md). Denote the limiting contrast by delta, its valuation by J, and the logarithmic pivot by L. We use J>=3e+1, v(x)=e, and v(L)=e. These are scalar-chart quantities.

In the normalized pre-pivot recurrence, the first pre-pivot unit is 1 if a=1, and is 1-p^(2e) modulo p^(2e+1) otherwise. At the pivot this unit is raised to p and multiplied by p^e. All other pre-pivot pivot terms have valuation >=2(p²-1). Therefore
```
L(a) = log(1-p^e) + p^(3e+1) 1[a>=2] mod p^(3e+2).
```
In the limiting equation, lifting on units in every nonlinear term gives -ΔL/delta=1 mod p^(e²).

For clarity, the delays and pre-pivot terms can be discarded here even in the shallow case. The single-chart difference C_j−x has valuation at least j+2e: the pivot forcing error costs at least j+2e, each pre-pivot cost h(p^(j+h)−1)−j meets it, each omitted delay costs at least e p^s−s for s>=j, and the matched delays gain at least s, giving induction. The e-valuations of the finite states follow in the same recurrence from the pivot leading term (all other terms are strictly higher). In the cross-copy equation at a matched delay s, j=r-s, the earlier aligned error >=J+j gains e(p^s−1)−s, giving >=J+r+e²−2. For the mixed difference, expand in delta and in the single-chart error. Using v(binomial(p^s,k))>=s−v_p(k), the cost relative to J+r is at least 2e+(k−1)J+e(p^s−k−1)−v_p(k)−s for 1<=k<p^s; the last k=p^s term cancels. This is minimized no lower than the k=1 bound 2e+e(p^s−2)−s >=e²−1, using J−e>=1 and v_p(k)<=k−1. The missing limiting delays gain >=e(p^s−1)−s with s>=r, hence again clear J+r+e²−2. Since e>=4, e²−2>=3e+2. The shared pre-pivot bound from the aligned comparison, relative to J+r, is h p^(r+h)−e h(h+1)/2−h−r. For r=1 the first three binomial terms bound it below by e h(h+1)/2+e² h²(h+1)/2−1, and it increases with r. The unpaired term (h=a+1>=2) relative to J+r similarly is h p^(r+h)−2h+1−e h(h+1)/2−2r, greater than 3e+2 by the same binomial bound. Thus no delayed charge contributes before the target cutoff.

The pivot contrast uses
```
(exp(p^r L(b))−exp(p^r L(a)))/(p^r ΔL)
 = exp(p^r L(a)) (1+p^r ΔL/2) mod p^(T+1).
```
In the error ratio R−1 this factor minus one is multiplied by -ΔL/delta, whose correction of order e² is immaterial since the factor minus one starts at u. If a=1, L(a) has no extra coefficient while ΔL has the new unit p^(3e+1), producing 1/2. If a>=2 the first factor already has that full unit and the difference of the pivots is of strictly higher order. This proves the formula. At p=5,a=1,b=2,r=1 the replay gives exact failure of the common exponential at digit 14, so this anchor-sensitive digit cannot be omitted.

## Newton and projective consequences

Let I be 1 if the earlier nodes included in a degree-j Newton entry contain the p-copy anchor, otherwise 0. The entry ratio is
```
(1-p^e)^(j p^r) [1+p^T (j-I/2)] mod p^(T+1).
```
Apply lifting to the common unit. If v_p(j)=2e+1 the digit at T is -j/p^(2e+1)−I/2; it can cancel when the p-copy anchor is present. If v_p(j)>2e+1, the digit at T is -I/2: the included anchor caps the delay no matter how many further carries the degree has. The two-/three-coefficient exponential identities are not enough to recover this named digit.

A cross ratio of four distinct ordered copy nodes is nevertheless unchanged through mod p^(T+1). Its two products have the same common exponential and each includes the unique earliest node once, so this first noncommon scalar digit balances as well. This extends [the projective cancellation](https://github.com/eliottcassidy2000/math/blob/0aa89b40ef34561168ff24ce00aacd98cacc8b87/research/kaczynski-witt-third-raw-digit-and-projective-cancellation.md), not a comparison of global endpoints.

Archive inputs: [integer wake decimation](https://github.com/eliottcassidy2000/math/commit/56ff2b0b38ad23838a76d0b009e11951505165ca) motivated keeping the distinguished anchor; [dyadic Frobenius polarization](https://github.com/eliottcassidy2000/math/commit/b0e9efd782cae281aeb6338f17432a1733d1363b) suggested checking named terms even when an overall scale agrees; [the binary pants Smith audit](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9) distinguishes intrinsic common-scale data from the mixed register. The marked-integral-lattice atlas gives the same distinction. None supplies a global descent statement.

Replay of 1,728 scalar contrasts; large-j columns are a product consequence, not a gigantic explicit matrix:
```js
const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
function v(a,p){if(!a)return Infinity;let n=0;while(a%p===0n){n++;a/=p}return n}
function chart(p,a,R,K){const out=[];for(let i=0;i<=a+R;i++){let d=p**BigInt(i),M=d*p**BigInt(K),z=p**BigInt(a);for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(out[j],p**BigInt(i-j),M);z=mod(z,M);if(z%d)throw Error("Witt");out.push(z/d)}return out}
function limit(p,c,K){const Q=p**BigInt(K),R=p**BigInt(K+2), ell=mod((1n-pow(c,R,Q*R))/R,Q);let x=0n;
 for(let i=0;i<K;i++){let y=ell;for(let s=1n;2n*p**s-s<BigInt(K);s++){const q=p**s;y-=pow(x,q,Q*q)/q;}x=mod(y,Q)}
 return x;
}
let checks=0,maxBoundary=null;
for(const p of [5n,7n,11n,13n]){
 const K=(Number(p)-1)*50+100,R=12, data=[];
 for(let a=1;a<=9;a++){const z=chart(p,a,R,K);data.push({z,x:limit(p,z[a],K)});}
 const e=p-1n;
 for(let a=1;a<9;a++)for(let b=a+1;b<=9;b++)for(let r=1;r<=R;r++){
  const {z:A,x:X}=data[a-1],{z:B,x:Y}=data[b-1],d=Y-X,J=BigInt(v(d,p)),w=p**J;
  const Q=p**(BigInt(r)+3n*e+2n);
  const f=(B[b+r]-A[a+r])/w,g=d/w;
  const shift=p**(BigInt(r)+3n*e+1n);const adj=a>=2?1n:(p+1n)/2n;const rhs=mod(pow(1n-p**e,p**BigInt(r),Q)*(1n+adj*shift),Q);
  if(mod(f-rhs*g,Q)!==0n)throw Error([p,a,b,r]);
  if(p===5n&&a===1&&b===2&&r===1)maxBoundary=v(f-pow(1n-p**e,p,Q*p**5n)*g,p);
  checks++;
 }
}
console.log({checks,maxBoundary});
```
