# The five smaller Sierpiński candidates: a reproducible clock sieve

[PrimeGrid's search](https://val2.primegrid.com/forum_thread.php?id=1647&menu=top) leaves five odd multipliers below 78557: 21181, 22699, 24737, 55459, 67607. Finding one prime k·2^n+1 for each would prove minimality. Exhausting exponents up to a finite bound without a prime does not prove any of the five is itself Sierpiński. Nothing in this note submits a result or joins a distributed search.

A prime p not dividing k excludes exactly one clock class n≡r mod ord_p(2) if the orbit of 1 under multiplication by 2 hits −1/k, and none otherwise. On the common clock L=720720, retain only periods dividing L, and use every prime p≤10^6. The exact surviving residue counts are respectively 14784, 6618, 16878, 23229, 5192. The Selfridge multiplier 78557 has zero survivors by the same computation. Thus this particular periodic bank cannot furnish a covering proof of any of the five.

Allowing every order instead, the same prime bound leaves the following numbers of exponents in [20,10^6]. These are counts *before* primality tests, not probable primes:
```
 k      survivors   first survivor
21181      7701           500
22699      3165           190
24737      8134           103
55459     10809           130
67607      2705           131
78557         0            --
```
A separate search of every survivor for 20≤n≤2500 rejected all of them by base 3: 14,12,20,25,7 and 0 survivors respectively on that short interval. For N=k·2^n+1 prime, 3^((N−1)/2) is ±1 mod N by Fermat, so these rejections are compositeness certificates. For a surviving Proth-form number a residue −1 would instead prove primality: for every prime divisor q of N, the base then has 2-primary order 2^n mod q, and q≥2^n+1>√N. There was no such discovery in this run.

## Replay: sieve by exact order and discrete log

```js
const K=[21181,22699,24737,55459,67607,78557],P=1000000,N=1000000,L=720720;
const f=new Uint8Array(P+1), S=K.map(()=>new Uint8Array(N+1)),
 W=K.map(()=>new Uint8Array(L));
for(let p=3;p<=P;p+=2){
 if(f[p])continue;if(p*p<=P)for(let j=p*p;j<=P;j+=2*p)f[j]=1;
 const pow=(x,e)=>{let r=1;for(;e;e=Math.floor(e/2)){if(e%2)r=r*x%p;x=x*x%p;}return r;};
 let t=p-1,m=t;
 for(let d=2;d*d<=m;d+=d===2?1:2){
  if(m%d)continue;while(m%d===0)m/=d;while(t%d===0&&pow(2,t/d)===1)t/=d;
 }
 if(m>1)while(t%m===0&&pow(2,t/m)===1)t/=m;
 const b=Math.ceil(Math.sqrt(t)),baby=new Map();
 for(let j=0,v=1;j<b;j++,v=2*v%p)baby.set(v,j);
 const z=pow(2,(t-b%t)%t);
 for(let i=0;i<K.length;i++){
  if(K[i]%p===0)continue;let v=(p-pow(K[i]%p,p-2))%p;
  if(pow(v,t)!==1)continue;
  for(let j=0;j<b;j++,v=v*z%p){
   const k=baby.get(v);if(k===undefined)continue;
   const r=(j*b+k)%t;
   for(let n=r||t;n<=N;n+=t)S[i][n]=1;
   if(L%t===0)for(let n=r;n<L;n+=t)W[i][n]=1;
   break;
  }
 }
}
const powBig=(a,e,m)=>{let b=1n;for(;e;e>>=1n){if(e&1n)b=b*a%m;a=a*a%m;}return b};
for(let i=0;i<K.length;i++){
 let first=0,count=0,checks=0;
 for(let n=20;n<=N;n++)if(!S[i][n]){
  count++;if(!first)first=n;
  if(n<=2500){const m=(BigInt(K[i])<<BigInt(n))+1n,z=powBig(3n,(m-1n)/2n,m);
   if(z===1n||z===m-1n)throw Error('no base-3 rejection');checks++;}
 }
 console.log(K[i],L-W[i].reduce((a,b)=>a+b),count,first,checks);
}
```
Every arithmetic operation in the small-prime sieve is exact as an integer Number since p²<2^53; large modular powers use BigInt. The sieve is meant as a transparent check and as a geometry of surviving residue classes, not a competitive replacement for PrimeGrid's work at far larger exponent heights.
