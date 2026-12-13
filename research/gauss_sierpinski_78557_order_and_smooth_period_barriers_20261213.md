# Two exact barriers for smaller Sierpiński covering systems

An odd k is Sierpiński if k·2^n+1 is composite for every positive n. **78,557 is Sierpiński:** the Selfridge primes 3,5,7,13,19,37,73 cover every exponent modulo 36. The [PrimeGrid Seventeen or Bust project](https://www.primegrid.com/forum_thread.php?id=13913) still tracks the five smaller unresolved values 21181, 22699, 24737, 55459, 67607. These certificates do not eliminate any candidate or prove minimality.

A finite prime cover assigns to each tested n at least one fixed prime dividing its term. The exponent class belonging to a prime p is one congruence class modulo ord_p(2). Thus a common period may always be taken to be the LCM of the individual orders.

## Results

For **each** of the five candidates:
1. Any finite prime cover includes at least three distinct primes with doubling orders **greater than 1,000,000**. In fact there is no cover whose common period divides lcm(1,…,1,000,000), even though that LCM is far larger than one million.
2. Any finite prime cover has a common period with a prime factor **greater than 100,000**. This excludes all 100,000-smooth periods, not just periods with their exponents capped by the above LCM. In particular there must be a covering prime whose doubling order has such a prime factor.

The first test uses three witness exponents per candidate. The smooth test uses one:
```
k         n for order limit     n for smooth limit
21181               620,860,1148                       68
22699               190,910,1414                      190
24737               991,1303,1471                      607
55459               130,586,706                      130
67607               531,2051,2411                      531
```

For a witness term N=k·2^n+1 and a candidate exponent product W, the certificate is the exact equality
```
gcd(N, (2^W mod N)−1) = 1.
```
Indeed any cover must block this specific term. If a blocking prime p|N has its order dividing W, it also divides 2^W−1, contradicting the certificate. In the first test W=lcm(1,…,1,000,000). In the second W is the product, over primes r≤100,000, of the largest power of r not exceeding N. This second W depends on the witness term. Every 100,000-smooth order of a divisor prime p|N divides W because ord_p(2)≤p−1<N. The computations avoid factoring the witness terms and use exact integer arithmetic throughout. They find no prime witness and do not assume that there must be a finite cover for a Sierpiński number.

The three witness exponents for a single candidate always differ by less than one million. If a prime divided two of their terms, its doubling order would divide their exponent difference and thus be at most one million. This contradicts the gcd certificates, so the cover must use three distinct large-order primes.

These tests complement [bounds on the number of covering primes](https://github.com/eliottcassidy2000/math/commit/fa05b585edcf12c02f2e474cc8c1466245391cee) and [the first smooth-period obstruction in the seminar](https://github.com/eliottcassidy2000/abstract-structures/commit/dd9177f84ab47fda3f7bc1e73d3625e8d6e7d448). PrimeGrid's [live table](https://primegrid.com/stats_sob_llr.php) distinguishes waiting and in-progress tests from completed tests; these fields alone are not an exhaustive unconditional exponent floor.

For Selfridge's cover, the respective residues are 0 mod 2, 1 mod 4, 1 mod 3, 11 mod 12, 15 mod 18, 27 mod 36 and 3 mod 9. The divisors are proper since all seven are smaller than the term even at n=1. The replay independently verifies every class of the period, as well as the twenty gcd certificates.

```js
"use strict";
const ks=[21181n,22699n,24737n,55459n,67607n];
function primes(B){const a=new Uint8Array(B+1),p=[];for(let i=2;i<=B;i++)if(!a[i]){p.push(BigInt(i));for(let j=i*i;j<=B;j+=i)a[j]=1;}return p}
function expBits(ps,N){let a=ps.map(p=>{let e=p;while(e*p<=N)e*=p;return e});while(a.length>1){const b=[];for(let i=0;i<a.length;i+=2)b.push(i+1<a.length?a[i]*a[i+1]:a[i]);a=b;}return a[0].toString(2)}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a<0n?-a:a}
function p2(bits,N){let a=1n;for(let i=0;i<bits.length;i++){a=a*a%N;if(bits.charCodeAt(i)===49){a+=a;if(a>=N)a-=N;}}return a}
const extra=[[860,1148],[910,1414],[1303,1471],[586,706],[2051,2411]];
const common=expBits(primes(1000000),1000000n),ps=primes(100000);
for(let i=0;i<ks.length;i++){
  const n1=[620,190,991,130,531][i],n2=[68,190,607,130,531][i];
  const m1=ks[i]*(1n<<BigInt(n1))+1n,m2=ks[i]*(1n<<BigInt(n2))+1n;
  const g1=gcd(m1,p2(common,m1)-1n),g2=gcd(m2,p2(expBits(ps,m2),m2)-1n);
  if(g1!==1n||g2!==1n)throw Error('failed '+ks[i]);
  for(const n of extra[i]){const N=ks[i]*(1n<<BigInt(n))+1n;if(gcd(N,p2(common,N)-1n)!==1n)throw Error("extra failed")}
  if(extra[i][1]-n1>1000000)throw Error("interval too wide");
  console.log(String(ks[i]),[n1,...extra[i]],n2,String(g1),String(g2));
}
const k=78557,B=[3,5,7,13,19,37,73],cover=Array(36).fill(null);
for(const p of B){let x=1,i=0;do{if((k*x+1)%p===0)for(let j=i;j<36;j+=order(p))cover[j]=p;x=x*2%p;i++;}while(x!==1)}
function order(p){let x=1,j=0;do{x=x*2%p;j++;}while(x!==1);return j}
if(!cover.every(p=>B.includes(p))||B.some(p=>36%order(p)))throw Error("Selfridge cover");
console.log("all 36 residues covered");
```
