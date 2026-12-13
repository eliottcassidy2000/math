# Sierpiński covering certificates need hundreds of distinct large primes

[PrimeGrid](https://www.primegrid.com/download/SOB-31172165.pdf) eliminated 10223 with the positive exponent 31,172,165; the five remaining candidates listed by [its Seventeen or Bust project](https://primegrid.com/forum_thread.php?id=7767) are 21181, 22699, 24737, 55459, 67607. The project remains active on its [status page](https://primegrid.com/server_status_subprojects.php). Selfridge's known cover makes 78557 an upper bound; it is not a minimality proof.

A finite covering certificate is a fixed set of odd primes P such that for every positive n some p in P divides k·2^n+1. Following [Pomerance's negative exponent trick](https://math.dartmouth.edu/~carlp/PDF/covertalklandscape.pdf#page=23), the same prime bank must hit k+2^a for every positive a: choose n≡−a modulo the common period of all the multiplicative orders of 2, with n positive, and multiply the congruence by 2^a.

**Packing lemma.** Let W be a set of a for which the numbers k+2^a have no prime divisor ≤B and are pairwise coprime. Then any finite cover contains at least |W| distinct primes >B. This conclusion does not assume that any witness is prime. One does not need to factor these integers to check it: for a<b, Δ=b−a, the gcd equals gcd(k+2^(a mod Δ), 2^Δ−1). Indeed a common divisor is odd, so the difference 2^a(2^Δ−1) gives the claimed gcd.

For B=1,000,000, I screened every exponent 1≤a≤32,768. For each of the five multipliers, **all** survivors of this finite prime sieve are pairwise coprime. Thus the candidate-by-candidate minimum requirements are:

| k | Distinct primes >1,000,000 required by any finite cover |
|---:|---:|
|21181|261|
|22699|93|
|24737|267|
|55459|356|
|67607|92|

The control k=78557 leaves no survivors. For it, prime bank {3,5,7,13,19,37,73} covers residues modulo 36; checking n=0,…,35 suffices since each order divides 36, and the smallest positive-exponent term already exceeds every bank prime. The code uses exact small modular arithmetic and BigInt gcd only. A finite obstruction to a small prime bank **does not eliminate a candidate**: it gives no positive-exponent prime and does not rule out a larger bank or an all-composite sequence with no finite cover.

```js
const K=[21181,22699,24737,55459,67607,78557],B=1000000,N=32768,M=256;
const sieve=new Uint8Array(B+1).fill(1);sieve[0]=sieve[1]=0;
for(let p=2;p*p<=B;p++)if(sieve[p])for(let j=p*p;j<=B;j+=p)sieve[j]=0;
const struck=K.map(()=>new Uint8Array(N+1));
for(let p=3;p<=B;p+=2)if(sieve[p]){
 let baby=new Map(), z=1;
 for(let j=0;j<M;j++,z=2*z%p){let t=baby.get(z);if(t===undefined)baby.set(z,[j]);else t.push(j);}
 let inv=1;for(let j=0;j<M;j++)inv=(inv%2?inv+p:inv)/2;
 for(let i=0;i<K.length;i++){
  let x=(p-K[i]%p)%p;
  for(let a=0;a<=N;a+=M,x=x*inv%p){
   let r=baby.get(x);if(r)for(const j of r)if(a+j>0&&a+j<=N)struck[i][a+j]=1;
  }
 }
}
const gcd=(a,b)=>{while(b){let r=a%b;a=b;b=r}return a};
const g=(k,a,b)=>{if(a>b)[a,b]=[b,a];const d=b-a;return gcd(BigInt(k)+(1n<<BigInt(a%d)),(1n<<BigInt(d))-1n)};
const results=[];
for(let i=0;i<K.length;i++){
 let W=[];for(let j=1;j<=N;j++)if(!struck[i][j])W.push(j);
 const adj=W.map(()=>new Set()),G=[];
 for(let a=0;a<W.length;a++)for(let b=a+1;b<W.length;b++){
  if(g(K[i],W[a],W[b])!==1n){adj[a].add(b);adj[b].add(a);G.push([a,b]);}
 }
 const all=new Set(W.map((_,i)=>i)), chosen=[], rem=new Set(all);
 const degree=j=>{let s=0;for(const v of adj[j])s+=rem.has(v);return s;};
 while(rem.size){let best=-1,deg=Infinity;for(const j of rem){let d=degree(j);if(d<deg){deg=d;best=j;if(!deg)break}}
  chosen.push(W[best]);rem.delete(best);for(const x of adj[best])rem.delete(x);
 }
 for(let a=0;a<chosen.length;a++)for(let b=a+1;b<chosen.length;b++)if(g(K[i],chosen[a],chosen[b])!==1n)throw Error("invalid");
 results.push({k:K[i],candidates:W.length,conflicts:G.length,chosen:chosen.length,first:chosen.slice(0,10),last:chosen.at(-1)});
}
const bank=[3,5,7,13,19,37,73];
if(bank.some(p=>2**36%p!==1))throw Error("period");
for(let n=0;n<36;n++)if(!bank.some(p=>((78557%p)*(2**n%p)+1)%p===0))throw Error("Selfridge");
const expected=[261,93,267,356,92,0];
if(results.some((x,i)=>x.chosen!==expected[i]||x.conflicts!==0))throw Error("census");
console.log(results);
```
