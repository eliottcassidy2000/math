# More restrictive Gilbreath collar, better conditional guarding

For the unique [cap-ten depth-30 core](https://github.com/eliottcassidy2000/math/commit/d666d8b56e7a62b310c4cfa52b5b6ef7e4e0d5490243536593c2), six additional guards fit under 47. For its [full 50-site collar](https://github.com/eliottcassidy2000/abstract-structures/commit/7217638b556f401aac655cf0c95171780eb895c7), the [six-guard ceiling rises to 59](https://github.com/eliottcassidy2000/abstract-structures/commit/666cdcf8bf29a4279b31b8a936834f5a6b2cab5b). **Yet a uniformly chosen CRT phase through 59 is almost three times as likely to guard every hole when conditioned on retaining the collar rather than just the core.** This is a count in the residue model, not a statement about the frequency of real primes; the occurrence has in fact been [excluded below 2^64](https://github.com/eliottcassidy2000/math/commit/25ab0a9ce48d36db718cdaa82a8fb75746eb24f2).

## Replace feasibility by all compatible residue charts

Work in ordinary offsets. For selected H and a prime p≤Q, the forbidden start residues are −H mod p. Independently choose each start residue uniformly among its complement, which by CRT is the uniform law on surviving starts modulo the wheel product. The eight potentially unguarded holes, after the forced wheel through 19, are 2,20,44,84,116,170,176,186 for both selected sets. At each new prime count every residue in the complement by the bitmask of holes it guards, **including** the multiple residues that guard none. Convolve by bitwise union, not sum of cardinalities. The denominator is the product of the numbers of allowed residues. No skipped-prime category may be added: each actual CRT chart has exactly one residue at every prime.

| Wheel ceiling | Core, all eight guarded | Collar, all eight guarded |
|---:|---:|---:|
| 47 | 13/840000 | 0 |
| 53 | 6319/100800000 | 17/138240 |
| 59 | 239051/1512000000 | 187/414720 |
| 107 | 0.4417% | 1.3475% |
| 211 | 1.5517% | 3.8668% |

So the first possible cover moves later, while typical conditional guarding at the later wheel becomes better. Extra selected offsets can forbid a residue that guarded a hole, but they also shrink the denominator even when they do not affect that hole's guard. This is the probabilistic counterpart of the [prime registry](https://github.com/eliottcassidy2000/abstract-structures/commit/69e13768e5666fa6fe2899ff9134a815e21b1f75).

## The asymptotic comparison is exact

Let F_H(Q) be the probability that at least one of the eight holes remains unguarded. Write U_H(Q) for the expected number unguarded. For a single hole s the survival factor at p is 1−1/(p−|H mod p|) if s is distinct from H modulo p, otherwise 1. For p>318 the offsets are all distinct (318 is the full span), so the factor depends only on k=|H|. For two holes the factor is 1−2/(p−k); after dividing by the single-hole factor its product tends to zero by divergence of the prime reciprocal sum. Finite inclusion–exclusion therefore gives F_H(Q)=(1+o(1))U_H(Q).

Each hole contributes the same further multiplicative comparison factor after 318. Thus, putting Q₀=10007, the limiting failure-probability ratio is exactly
```
 lim F_collar(Q)/F_core(Q)
 = U_collar(Q₀)/U_core(Q₀) · ∏_(p>Q₀) (1−18/((p−50)(p−33))).
```
The tail product converges and lies between 1−18/9958 and 1, by bounding the sum over **all** integers n≥10008 by the telescoping series with denominator (n−50)(n−49). The exact finite ratio through Q₀ lies between 0.7946 and 0.7947. Accordingly the limit lies strictly between **0.793 and 0.795**: conditioning on the collar reduces late-wheel guard failure by about one fifth.

## Replay

```js
const C=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const S=[2,20,44,84,116,170,176,186];
const F=[-34,-28,-24,-18,-10,-6,...C,224,234,240,242,246,252,254,260,266,270,276,284];
const mod=(x,p)=>(x%p+p)%p;
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
const ps=Array.from({length:10006},(_,i)=>i+2).filter(prime);
function count(H){
 let D=1n,a=S.map(()=>1n),A=Array(256).fill(0n);A[0]=1n;let vals=[];
 for(const p of ps){
  const R=new Set(H.map(x=>mod(x,p))),m=p-R.size;
  if(!m)throw Error("inadmissible");
  D*=BigInt(m);
  a=a.map((v,i)=>v*BigInt(m-(R.has(mod(S[i],p))?0:1)));
  if(p>211)continue;
  let b=new Map();
  for(let r=0;r<p;r++)if(!R.has(r)){
   let k=0;S.forEach((s,i)=>{if(mod(s,p)===r)k|=1<<i;});
   b.set(k,(b.get(k)??0n)+1n);
  }
  const Z=Array(256).fill(0n);
  for(let j=0;j<256;j++)for(const [k,v] of b)Z[j|k]+=A[j]*v;
  A=Z;
  if([47,53,59].includes(p)){
   const g=(x,y)=>y?g(y,x%y):x,k=g(A[255],D);
   vals.push(String(A[255]/k)+"/"+String(D/k));
  }
 }
 return [a.reduce((x,y)=>x+y),D,vals];
}
const [a,b,U]=count(C),[c,d,V]=count(F);
if(String(U)!=="13/840000,6319/100800000,239051/1512000000"||
   String(V)!=="0/1,17/138240,187/414720")throw Error("CRT count");
if(!(7946n*a*d<10000n*c*b&&10000n*c*b<7947n*a*d))throw Error("tail input");
```
