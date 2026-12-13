# Sierpiński’s 78,557: the minimum prime cover is unique

**Exact finite-cover statements.** Classic Sierpiński numbers are odd positive k for which every k·2^n+1, n≥1, is composite. PrimeGrid’s [2026 project update](https://www.primegrid.com/forum_thread.php?id=13913) lists **21,181; 22,699; 24,737; 55,459; 67,607** as the five unresolved smaller k. Its [official report](https://www.primegrid.com/download/SOB-31172165.pdf) eliminated 10,223 with exponent 31,172,165. We do not find a prime for any remaining k or prove that 78,557 is smallest.

## 1. Seven primes, and only this seven-prime set

A fixed-prime cover must assign a prime divisor to every positive exponent. Selfridge’s primes give the following residue tests:

| Prime | Order of 2 | Exponent residue |
|---:|---:|---:|
| 3 | 2 | 0 |
| 5 | 4 | 1 |
| 7 | 3 | 1 |
| 13 | 12 | 11 |
| 19 | 18 | 15 |
| 37 | 36 | 27 |
| 73 | 9 | 3 |

The classes cover every residue modulo 36. Every listed prime is smaller than every term with n≥1, so this proves all terms composite.

For a lower certificate, the terms at exponents 2, 3, 5, 7, 11, 15, 27 are pairwise coprime. Any cover needs at least seven primes. Write A for the product of these seven terms: a minimum-cardinality cover can use only primes dividing A. At exponents 6, 39, 9, 19, 23, 51, 63 the gcds of the terms with A are, respectively, 3, 73, 5, 7, 13, 19, 37. Each of those primes is thus forced, making this the **unique seven-prime cover**, independent of how exponent certificates are assigned. This is a minimum over fixed prime sets for this k, not a minimum over Sierpiński numbers.

The same seven primes are individually mandatory in **any** cover limited to primes at most one million, even if it uses more than seven primes: at exponents 18, 17, 7, 71, 15, 63, 111 the only prime divisors at most one million are respectively 3, 5, 7, 13, 19, 37, 73. This is a bounded-height statement only; other prime divisors can be larger.

## 2. Required large-order primes for the five smaller candidates

For each candidate, one can exhibit the following numbers of terms that are pairwise coprime, whose prime factors are all greater than 100,000 **and** have multiplicative order of 2 greater than 128. Any cover therefore needs at least this many distinct such primes. This is not an assertion that a cover exists for any of them or that this lower count is optimal.

| k | Forced distinct primes >100,000 of order >128 | Last selected exponent |
|---:|---:|---:|
| 21181 | 69 | 8108 |
| 22699 | 32 | 7894 |
| 24737 | 89 | 8143 |
| 55459 | 100 | 8146 |
| 67607 | 27 | 7811 |

The sieve tests odd primes p≤100,000 using the orbit k→2k→4k modulo p, with p∣k excluded. If the orbit closes, all hits recur with its period. If it does not close before the exponent cutoff, there is at most one hit in the screened range. For every d≤128, gcd with 2^d−1 detects factors of order dividing d; for n≡r (mod d) the gcd is the same as for exponent r. This filters small orders independently of the size of the prime. The remaining exponents are considered in increasing order; accept a term only if it is coprime to all those already accepted. For t<n their gcd equals gcd(k·2^(t mod (n−t))+1,2^(n−t)−1), by reducing the later term against the earlier one. The argument involves no unproved primality claim about any large term. It only imposes a necessary condition on a finite fixed-prime cover, not on all ways to certify individual terms composite.

## Standalone Node.js replay

```js
function check78557() {
 const k=78557n, term=n=>(k<<BigInt(n))+1n;
 const S=[2,3,5,7,11,15,27], W=[6,39,9,19,23,51,63];
 const P=[3,73,5,7,13,19,37], H=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],
   [19,18,15],[37,36,27],[73,9,3]];
 const gcd=(a,b)=>{while(b){const t=a%b;a=b;b=t;}return a;};
 for(const [p,d,r] of H) {
    let x=1, t=0;
    do {x=2*x%p;t++;} while(x!==1);
    if(t!==d || term(r)%BigInt(p))throw Error("invalid cover residue");
 }
 for(let n=0;n<36;n++)if(!H.some(([,d,r])=>n%d===r))throw Error("uncovered");
 for(let i=0;i<S.length;i++)for(let j=0;j<i;j++)
   if(gcd(term(S[i]),term(S[j]))!==1n)throw Error("noncoprime");
 const A=S.reduce((a,n)=>a*term(n),1n);
 W.forEach((n,i)=>{if(gcd(A,term(n))!==BigInt(P[i]))throw Error("not forced");});
 const L=1000000, sieve=new Uint8Array(L+1);
 const witnesses=[18,17,7,71,15,63,111].map(term), hits=witnesses.map(()=>[]);
 for(let p=2;p<=L;p++)if(!sieve[p]){
   for(let j=p*p;j<=L;j+=p)sieve[j]=1;
   for(let i=0;i<witnesses.length;i++)if(witnesses[i]%BigInt(p)===0n)hits[i].push(p);
 }
 if(hits.some((a,i)=>a.length!==1||a[0]!==H[i][0]))throw Error("height witness");
}
function checkCandidates() {
const KS=[21181,22699,24737,55459,67607], N=8192,B=100000,L=128;
const sieve=new Uint8Array(B+1), P=[];
for(let p=2;p<=B;p++)if(!sieve[p]){P.push(p);for(let j=p*p;j<=B;j+=p)sieve[j]=1;}
const gcd=(a,b)=>{while(b){const t=a%b;a=b;b=t;}return a;};
const out=[];
for(const k of KS){const bad=new Uint8Array(N+1);
for(const p of P){if(p===2||k%p===0)continue;let x=k%p, start=x,n=0,hit=-1;
 do {if(x===p-1)hit=n; x=x*2%p;n++;}while(x!==start&&n<=N);
 if(hit>=0)for(let j=hit;j<=N;j+=n)bad[j]=1;
}
for(let d=2;d<=L;d++){const m=(1n<<BigInt(d))-1n; for(let r=0;r<d;r++)
 if(gcd((BigInt(k)<<BigInt(r))+1n,m)>1n)for(let j=r;j<=N;j+=d)bad[j]=1;
}
const e=[];
for(let n=1;n<=N;n++)if(!bad[n]&&e.every(t=>{const d=n-t;return gcd((BigInt(k)<<BigInt(t%d))+1n,(1n<<BigInt(d))-1n)===1n;}))e.push(n);
out.push([k,e.length,e.at(-1),e]);}
return out;
}
check78557();
const result=checkCandidates().map(row=>row.slice(0,3));
const expected=[[21181,69,8108],[22699,32,7894],[24737,89,8143],[55459,100,8146],[67607,27,7811]];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
console.log(result);
```
