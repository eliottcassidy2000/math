# Four short phase reads reject 706,779 width-83 candidate tapes

This is a measured leaf filter on all **1,034,534** candidates emitted at landing 4 in the [fixed (32,32) ascent certificate](https://github.com/eliottcassidy2000/math/commit/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff), not just its two last tapes. The [short ternary registers](https://github.com/eliottcassidy2000/math/commit/21fce16f09235e49cf9843fd1248a50dae4cd3a2), [minimal mark pairs](https://github.com/eliottcassidy2000/math/commit/8853842f1a7f95d962b31045e522cc129e52ca7f), [all-key lookup](https://github.com/eliottcassidy2000/abstract-structures/commit/fded8793496ab6cdee34c41050f3b5eb06ed96e7) and [dyadic-only alternatives](https://github.com/eliottcassidy2000/math/commit/ac44c8e400a6e98ef3fc556376e5bc8c32949c54) give distinct comparisons. Put their filters on the same immutable TSV.

| Prime | Kept phase data | Tapes rejected |
| --- | --- | ---: |
| 82,241 | x mod 81, original Pell mark | 258,609 |
| 139,969 | x mod 6,561, dyadic mark | 258,290 |
| 131,071 | dyadic mark only | 258,193 |
| 51,199 | dyadic mark only | 259,177 |

The first bank rejects 452,322; the dyadic-only bank 452,563. They overlap on 198,106 tapes, so together they reject **706,779** (about 68.3%) and let **327,755** proceed. The cheap dyadic-only pair alone gives the first roughly 43.7% cut; running the short ternary pair after it gives 254,216 more. These counts report which already-emitted tapes a leaf check can avoid passing downstream, **not** saved DFS visits or sufficient evidence to prune a whole prefix. No increase in the inverse-length frontier is claimed.

**Exact scope of mark erasure.** Compare the *sets of squared Pell coordinates* at each ternary key, not just counts or end verdicts. At 82,241, dropping the dyadic mark leaves the same lookup for all 81 keys. At 139,969, dropping the original Pell mark changes 972 of the 6,561 keys in the unconstrained table, but **none** of the keys congruent to 4 modulo 9. The width-83 sieve uses exactly all 729 keys in that residue class. Thus the erasure at 139,969 is safe pointwise on this carrier even before evaluating the final coefficient pair, and is not a blanket identity of the full tables. The conditional pointwise identity can be used at another width only on tapes for which the same coarse-key premise is verified.

## Replay

Use the immutable sharded-83.tsv in the pinned exact certificate. For each prime, generate the actual orbit of (1,1) under multiplication by 5+2√6. At each short modulus, generate that orbit too. A projected tuple of marks is kept iff all its congruences are pairwise gcd-compatible, which by generalized CRT means one common integral exponent. Store only the resulting squared coordinates for each key. The running affine coefficients supply the endpoint argument and the ternary key, by exact division before modular inversion. The two omitted-coordinate comparisons are made on the whole lookup, not just the leaf sample.

The output JSON is SHA-256 785d1b85664a74bbf5d6e938cb251ead6c318763c51fba78effd484da6dd1dcb including final newline. Its six bits are, in order, the first two primes with reduced marks, those two with all marks retained, and the last two dyadic-only primes. The reduced/all bit pairs agree on every tape.

~~~js
const assert=require('node:assert/strict');
const fs=require('fs'),rl=require('readline');
const P=14755320499n,J=3n**20n,K=92064214136n,R=2944409909n,N=Number(P-1n),D=16n;
const E=[4920977179,13043710528,5666050279,12298637428], S=[23573,64920,89109,130456];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
const same=(a,m,b,n)=>(a-b)%gcd(m,n)===0;
const mod=(a,m)=>(a%m+m)%m;
function inv(a,m){let [u,v]=[1n,0n],b=m;a=mod(a,m);while(b){const q=a/b;[a,b,u,v]=[b,a%b,v,u-q*v];}assert.equal(a,1n);return mod(u,m)}
function orb(p){
 let a=1,b=1,t=[];
 do{t.push(b*b%p);[a,b]=[(5*a+12*b)%p,(2*a+5*b)%p]}while(a!==1||b!==1);
 return t;
}
function build(p,q,add){
 const T=orb(p),C=q===1?[0]:orb(q),d=T.length,m=C.length;
 const V=[E,S],M=[N,131072],look=Array.from({length:q},()=>new Set());
 const eg=gcd(d,m),buckets=Array.from({length:eg},()=>[]);
 for(let k=0;k<m;k++)buckets[k%eg].push(k);
 for(let e=0;e<d;e++){
  const left=V[0].filter(z=>same(z,M[0],e,d)),right=V[1].filter(z=>same(z,M[1],e,d));
  if((add&1)&&!left.length||(add&2)&&!right.length)continue;
  for(const k of buckets[e%eg]){
   const l=add&1?left.filter(z=>same(z,M[0],k,m)):[null],r=add&2?right.filter(z=>same(z,M[1],k,m)):[null];
   if(l.some(z=>r.some(w=>z===null||w===null||same(z,M[0],w,M[1]))))look[C[k]].add(T[e]);
  }
 }
 const sq=new Uint8Array(p);
 for(let j=0;j<p;j++)sq[j*j%p]=1;
 return {p,q,d,m,mark:look.map(x=>[...x]),sq,pb:BigInt(p),qb:BigInt(q),cache:new Map()};
}
const banks=[build(82241,81,1),build(139969,6561,2),build(82241,81,3),build(139969,6561,3),build(131071,1,2),build(51199,1,2)];
const equal=(a,b)=>a.length===b.length&&a.every(x=>b.includes(x));
assert(banks[0].mark.every((a,i)=>equal(a,banks[2].mark[i])));
assert(banks[1].mark.every((a,i)=>i%9!==4||equal(a,banks[3].mark[i])));
assert.equal(banks[1].mark.filter((a,i)=>!equal(a,banks[3].mark[i])).length,972);
const seen=new Set();

function inspect(bank,h,c,ca,co,t){
 const {p,q,pb,qb,sq,cache,mark}=bank;
 let k=cache.get(h);
 if(!k){
  const F=3n**BigInt(h)*D*P;
  const A=8n*J*ca;
  k={a:Number(mod(F*A,pb)),f:Number(mod(F*D*P,pb)),b:Number(mod(F*ca*K,pb)),s:inv(ca/27n,qb),i8:inv(8n,qb)};
  cache.set(h,k);
 }
 const x=Number(mod((((P*R-K)/J)-P*t*k.s)*k.i8,qb));
 const b=(k.b+k.f*Number(mod(co,pb)))%p;
 return mark[x].some(y=>sq[(k.a*y+b)%p]);
}
(async()=>{
 const counts=Array(64).fill(0),examples=[];
 let n=0;
 for await(const line of rl.createInterface({input:fs.createReadStream('sharded-83.tsv'),crlfDelay:Infinity})){
  const [_,l,hs,cs,cas,cos,word]=line.split(' '),h=+hs,c=BigInt(cs),ca=BigInt(cas),co=BigInt(cos);
  assert.equal(l,'83');const X=ca*R+D*co;assert.equal(X%(3n**23n),0n);
  const t=X/(3n**23n);
  const v=banks.map(z=>inspect(z,h,c,ca,co,t));
  const Q=6561n,k0=banks[1].cache.get(h);
  const x=Number(mod(((P*R-K)/J-P*t*k0.s)*k0.i8,Q));
  assert.equal(x%9,4);seen.add(x);
  const k=v.reduce((s,b,i)=>s+Number(!b)*2**i,0);counts[k]++;examples[k]??=word;n++;
 }
 assert.equal(n,1034534);assert.equal(seen.size,729);
 console.log(JSON.stringify({counts,examples,stats:banks.map(({p,q,d,m,mark})=>[p,q,d,m,mark.filter(z=>z.length).length,Math.max(...mark.map(z=>z.length))])}));
})()
~~~
