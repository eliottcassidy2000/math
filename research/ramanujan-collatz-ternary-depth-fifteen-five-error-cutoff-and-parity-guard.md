# Sharp Pell address cutoffs through depth fifteen and five errors

Extend the [depth-13 inventory](https://github.com/eliottcassidy2000/math/blob/cf611ff103ca49349d0c465aa75bb0117611e02a/research/collatz-pell-ternary-mark-robust-cutoff-table-to-depth13.md) and the [one-error depth-9–11 calculation](https://github.com/eliottcassidy2000/math/blob/9a23bb7f159b87d6cbd3b3475b56eb103c5a8403/research/ramanujan-collatz-ternary-address-next-three-sharp-prime-cutoffs.md). In e≡1 mod 3, the least maximum prime for recovering e mod 3^a against t erroneous whole prime square reports is:
```
 a       t=1         t=2          t=3          t=4          t=5
10     2480057     4015331      5314411      6849683      7794467
11     8503057    13817467     15234641     23737699     30823577
12    36137987    57395627     73338857    102036673    128608721
13    86093443   175375531    223205219    280600849    455976379
14   573956281  1492286329   1693171027   1961017291   2219297617
15  1492286329  2582803259   2955874841   3070666099   3415039867
```
Through the fifth-error cutoff in each row, no two eligible centers coincide even modulo 3^a. This extends a finite test, not a theorem that such coincidences never occur.

## Guard odd differences separately

Call a row strong when the square period contains 3^a. At any cutoff in the displayed search, if two exponents differ by an **even** Δ and have different target marks, no strong row agrees directly. A strong row can agree by reflection only when its center is 2 mod 3 and, for an even period, the center is even. Call these centers eligible. Two eligible strong rows cannot both agree if their centers differ mod 3^a, as verified here. Thus even differences give at least S−1 separation when S strong rows have an eligible center, and S otherwise.

A possible concern is an odd Δ, which can reach an odd reflection center unavailable to the lower-bound construction. Eleven weak rows resolve it uniformly: primes 7,29,73,97,101,103,127,149,193,223,241 have even periods and no center or an even center. Every odd Δ differs at all eleven. Therefore this parity case cannot obstruct any t≤5 in the table. Reading all strong rows plus these guards suffices.

For the lower bound include **every** weak prime, not just the guards. Take Δ even, divisible by their periods and by 3^(a−1), with v_3(Δ)=a−1. Then all weak rows agree. If there is any eligible center c modulo L, choose e with 2e+Δ≡c mod L. This is solvable by the parity condition and forces the correct e≡1 lane. The chosen reflection agrees, so the observed distance can be S−1; in the absence of an eligible center the distance is at most S. This makes the first crossing of S−1_(eligible)≥2t+1 exact. The full periods are not the prime moduli and no repeated reports are used.

## Replay

Use exact BigInts for the torus operations; all tested rational primes and trial-divisor bounds are exactly represented as Numbers. The candidate progression p=±1 mod 2·3^a follows from the square order dividing (p−(6/p))/2.
```js
const mul=(a,b,p)=>[(a[0]*b[0]+6n*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p];
function pow(a,e,p){
 let z=[1n,0n];for(;e;e>>=1n,a=mul(a,a,p))if(e&1n)z=mul(z,a,p);return z;
}
function factors(n){
 const a=[];for(let q=2;q*q<=n;q++)if(n%q===0){a.push(q);while(n%q===0)n/=q;}
 if(n>1)a.push(n);return a;
}
function prime(n){
 if(n%2===0)return n===2;
 for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return n>1;
}
function ord(n){
 const p=BigInt(n),v=[49n%p,20n%p],ct=pow([6n%p,0n],(p-1n)/2n,p)[0]===1n?1:-1;
 let L=(n-ct)/2;
 for(const q of factors(L))while(L%q===0){const z=pow(v,BigInt(L/q),p);
   if(z[0]!==1n||z[1]!==0n)break;L/=q;}
 return L;
}
function center(n,L){
 const p=BigInt(n),v=[49n%p,20n%p],B=Math.ceil(Math.sqrt(L)),tab=new Map();
 let x=[7n%p,2n%p];for(let j=0;j<B;j++){tab.set(x[0]*p+x[1],j);x=mul(x,v,p);}
 const J=pow(v,BigInt((L-B%L)%L),p);
 x=[7n%p,(p-2n)%p];
 for(let i=0;i<=B;i++){const j=tab.get(x[0]*p+x[1]);
   if(j!==undefined&&i*B+j<L)return i*B+j;x=mul(x,J,p);}
 return null;
}
for(const p of [7,29,73,97,101,103,127,149,193,223,241]){
 const L=ord(p),c=center(p,L);if(L%2||c!==null&&c%2)throw [p,L,c];
}
for(let a=10;a<=15;a++){
 const N=3**a,seen=new Set(),out=[];let S=0;
 for(let k=1;out.length<5;k++)for(const sign of [-1,1]){
   const p=2*N*k+sign;if(!prime(p))continue;
   const L=ord(p);if(L%N)continue;
   const c=center(p,L);S++;
   if(c!==null&&c%3===2&&(L%2===1||c%2===0)){
      if(seen.has(c%N))throw [a,p,c];seen.add(c%N);
   }
   if(S-Number(seen.size>0)>=2*out.length+3)out.push(p);
 }
 console.log(a,out);
}
```

This protects the initial-lane address against faults in the observation model. It does not assert that those prime reads are used by the actual Collatz verifier, or move its inverse-length bound.
