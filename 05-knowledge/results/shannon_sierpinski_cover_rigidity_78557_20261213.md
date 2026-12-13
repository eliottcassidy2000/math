# Seven covering primes are forced below seventy: the 78,557 certificate

Let A_k(n)=k·2^n+1 for n≥1. Here a finite prime cover is a set of primes such that every A_k(n) is divisible by a member of the set. No implication that all Sierpiński sequences have finite covers is assumed.

For k=78557 the standard seven primes, in the order (3,7,19,5,13,37,73), divide respectively on exponent classes (0 mod 2, 1 mod 3, 15 mod 18, 1 mod 4, 11 mod 12, 27 mod 36, 3 mod 9). This covers modulo 36, with every covering prime proper. See [PrimeGrid's project summary](https://primegrid.com/forum_thread.php?id=13913).

## Robust uniqueness from coprimality

For each of the seven primes p_i, choose 64 terms divisible by p_i and by none of the six other known primes. Strip the full p_i-power from each chosen term. The 448 stripped terms can be made pairwise coprime. The deterministic replay below gives the largest selected exponents, by prime in the order above, as
    438, 1675, 3363, 797, 959, 3915, 3459.

If a cover omits t of the standard primes, it must hit 64t of the stripped terms with distinct new primes, while also containing its 7−t standard primes. Thus its size is at least 7+63t. In particular the standard cover is unique at size seven, and **every cover of size below 70 contains all seven standard primes**. This is a lower bound for the minimum alternative cover if one exists, not an assertion that an alternative exists.

## The five smaller unresolved candidates

PrimeGrid lists 21181, 22699, 24737, 55459, 67607 below 78557. Exact pairwise-coprime term packings give covering-cardinality lower bounds of **150, 75, 156, 193, 71**, respectively, using positive exponents ≤8192. Each chosen term must have its own prime in every cover. These exclusions do not find a prime term or exclude a cover of greater size. Thus they do not prove minimality of 78557.

## Exact JavaScript replay

```js
const gcd=(a,b)=>{while(b){const t=a%b;a=b;b=t}return a};
const PS=[3n,7n,19n,5n,13n,37n,73n], K=78557n;
const sets=PS.map(()=>[]), residual=[];
for(let n=1;n<=6000;n++){
  const t=(K<<BigInt(n))+1n;
  const ids=PS.map((p,i)=>t%p===0n?i:-1).filter(i=>i>=0);
  if(ids.length!==1 || sets[ids[0]].length>=64)continue;
  let v=t,p=PS[ids[0]];
  while(v%p===0n)v/=p;
  if(residual.some(w=>gcd(w,v)!==1n))continue;
  sets[ids[0]].push(n);residual.push(v);
  if(sets.every(s=>s.length===64))break;
}
console.log(sets.map(s=>[s.length,s.at(-1)]));

const P=[];
for(let p=3;p<=20000;p+=2)if(P.every(t=>t*t>p||p%t))P.push(p);
for(const k of [21181,22699,24737,55459,67607]){
  const N=8192,c=new Uint16Array(N+1);
  for(const p of P){
    let a=k%p;if(!a)continue;
    for(let n=1;n<=N;n++){a=2*a%p;if(a===p-1)c[n]++;}
  }
  const Q=Array.from({length:N},(_,i)=>i+1).sort((a,b)=>c[a]-c[b]||a-b), S=[];
  const M=Array.from({length:N+1},(_,i)=>(1n<<BigInt(i))-1n);
  const V=Array.from({length:N+1},(_,i)=>(BigInt(k)<<BigInt(i))+1n);
  for(const n of Q)if(S.every(m=>gcd(V[Math.min(m,n)],M[Math.abs(m-n)])===1n))S.push(n);
  console.log(k,S.length,Math.max(...S));
}
```

The small-prime count only orders candidates for the packing. The actual check is exact, by
    gcd(A_k(m),A_k(n)) = gcd(A_k(min(m,n)),2^|m−n|−1).
Taking the larger term minus the shorter term times the corresponding power of two proves the identity.

## Complementary stronger bounds for the smaller candidates

A concurrent [signed-exponent CRT digit proof](https://github.com/eliottcassidy2000/math/commit/21b262a0053e41e80279020b25b5c207f1c2d7af) strengthens the respective numerical lower bounds to 9,587,745; 1,794; 549; 2,130; and 1,915. The smaller gcd-only replay here is a separate, non-factorization certificate, not a claim of the strongest current bounds. The private-cofactor rigidity result above addresses the already established 78,557 case, not those five candidates.
