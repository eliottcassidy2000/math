# A finite-cover size obstruction for the five unresolved Sierpiński candidates

**Proved finite certificates, not a minimality proof.** A Sierpiński number is an odd positive k for which every k·2^n+1, n≥1, is composite. Selfridge's seven-prime cover proves k=78,557 is one. The [PrimeGrid project record](https://www.primegrid.com/forum_thread.php?id=1647) still lists five smaller candidates: 21,181; 22,699; 24,737; 55,459; 67,607. One proven prime for each would eliminate them. Failure of a finite cover is neither primality nor an elimination.

## Obstruction

Fix a witness exponent n₀ and N=k·2^n₀+1. Let E_B be the product over primes ℓ≤B of the highest power ℓ^j strictly below N. If
```
gcd(N, 2^E_B−1) = 1,
```
then **every finite prime covering of the exponent sequence must contain at least the smallest prime strictly above B**. In particular, a classical cover using seven or any other small number of primes cannot work for the candidates below.

First, since the order of 2 modulo a prime p|N divides p−1<N, the gcd test says no p|N has B-smooth multiplicative order (all its prime factors at most B). Now suppose a finite set P of odd primes covers every positive exponent by divisibility. Each prime not dividing k can hit at most one residue class modulo its order t_p=ord_p(2); primes dividing k never hit. Let L be the LCM of all B-smooth parts of the orders in P. On the progression n=n₀ mod L, primes with completely smooth orders miss everywhere. Each prime with nonsmooth order can cover at most 1/r_p of that progression, where r_p is the full part of t_p supported on primes greater than B: gcd(t_p,L) is exactly the smooth part. Taking a common period in the progression, the union bound gives
```
1 ≤ sum over nonsmooth orders hit on the progression of 1/r_p.
```
Each term is at most the reciprocal of the next prime strictly greater than B, giving the claimed cardinality lower bound. This applies even if the divisors in the proposed cover are arbitrarily large; the certificate bounds how much of *one exponent progression* each can cover, not their numerical sizes.

## Exact bounds

| k | n₀ | verified B | minimum number of primes in any finite cover |
| ---: | ---: | ---: | ---: |
| 21,181 | 620 | 1,000,000 | 1,000,003 |
| 22,699 | 190 | 1,000,000 | 1,000,003 |
| 24,737 | 991 | 1,000,000 | 1,000,003 |
| 55,459 | 130 | 1,000,000 | 1,000,003 |
| 67,607 | 531 | 1,000,000 | 1,000,003 |

The million-cutoff bounds do not claim first-failure cutoffs. None of these witnesses eliminates a candidate: each is composite, as shown by its failing base-2 Fermat test.

As a smaller check on [Deloin's published proposed nine-prime bank for 22,699](https://www.scienpress.com/uploadfiles/RS_numbers%20-%20English_v01.pdf), the actual order modulo 53 is 52, not 72. Its full bank {3,5,7,11,13,17,19,53,73} leaves 48 uncovered residues modulo 4,680, the first being 190. This invalidates that covering argument, not the candidate itself. For comparison, [Filaseta–Finch–Kozek, p.2](https://people.math.sc.edu/filaseta/papers/SierpinskiEtCoPap5.pdf) gives Selfridge's successful classes for 78,557; the replay shows that they cover 23 residues once and 13 twice modulo 36, and all their prime divisors are proper for n≥1.

The [A203069 inherited-divisor clock](https://github.com/eliottcassidy2000/math/commit/75fae5317ffc247afb0e7bda8c2eff38a14c69f3) is the literal bridge: LCMs synchronize orders, but here separating orders into smooth and rough parts exposes the limiting coverage. It does not transfer primality or minimality. The next useful test is either a genuine prime witness for one of the five or a proof excluding all finite covering orders for a candidate; even the latter would not alone prove minimality.

## A large prime is mandatory as well

Suppose all cover primes p were at most X=2^28. The total covering capacity on the same progression is bounded above by summing 1/ℓ over pairs of primes (ℓ,p) with ℓ>1,000,000, p≤X and ℓ|(p−1). Counting every qualifying pair is harmless overcounting: each eligible covering prime has at least one such ℓ, and its capacity is at most 1/ℓ for each of them. Enumerating p=2jℓ+1 gives exactly 3,600,235 such pairs. Rounding every 10⁹/ℓ upward gives the integer sum 935,191,038 < 10⁹. Thus no finite cover of any of the five candidates can use only primes at most 268,435,456.

```js
const X=2**28,B=1000000,C=new Uint8Array((X>>>4)+1);
const dead=x=>{const i=x>>>1;return C[i>>>3]>>(i&7)&1;};
function kill(x){const i=x>>>1;C[i>>>3]|=1<<(i&7);}
kill(1);
for(let p=3;p*p<=X;p+=2)if(!dead(p))for(let v=p*p;v<=X;v+=2*p)kill(v);
let S=0,T=0;
for(let ell=B+1;ell<=X/2;ell+=2)if(!dead(ell)){
 const w=Math.floor((10**9+ell-1)/ell);
 for(let p=2*ell+1;p<=X;p+=2*ell)if(!dead(p)){S+=w;T++;}
}
if(S!==935191038||T!==3600235||S>=10**9)throw Error("large-prime bound");
console.log({X,S,T});
```

## Replay

The modular powers are composed, so the enormous integer E_B is never constructed. All gcd and divisibility computations use exact integers.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,e,N){let x=1n;for(;e;e>>=1n,a=a*a%N)if(e&1n)x=x*a%N;return x}
function primeList(B){const seen=new Uint8Array(B+1),P=[];for(let p=2;p<=B;p++)if(!seen[p]){P.push(BigInt(p));for(let j=p*p;j<=B;j+=p)seen[j]=1}return P}
function test(k,n,checkpoints){
 const N=(BigInt(k)<<BigInt(n))+1n, P=primeList(Math.max(...checkpoints));let x=2n,j=0;
 return checkpoints.map(B=>{while(j<P.length&&P[j]<=BigInt(B)&&P[j]<N){const q=P[j++];let b=q;while(b*q<N)b*=q;x=pow(x,b,N);}return String(gcd(x-1n,N));});
}
const rows=[[21181,620,1000000],[22699,190,1000000],[24737,991,1000000],[55459,130,1000000],[67607,531,1000000]];
for(const [k,n,...B] of rows){const val=test(k,n,[10000,...B]);const N=(BigInt(k)<<BigInt(n))+1n;if(val[0]!=='1'||val[1]!=='1'||pow(2n,N-1n,N)===1n)throw Error('certificate checkpoint');console.log({k,n,B,val});}
const bank=[3,5,7,11,13,17,19,53,73].map(BigInt);
const uncovered=[];
for(let n=0;n<4680;n++)if(bank.every(p=>(22699n*pow(2n,BigInt(n),p)+1n)%p!==0n))uncovered.push(n);
if(uncovered.length!==48||uncovered[0]!==190)throw Error('Deloin replay');
const cover=[[3,0,2],[5,1,4],[7,1,3],[13,11,12],[19,15,18],[37,27,36],[73,3,9]];
const mult=Array(8).fill(0);
for(let n=0;n<36;n++){
 let count=0;for(const [p,a,t] of cover){
  const yes=(78557n*pow(2n,BigInt(n),BigInt(p))+1n)%BigInt(p)===0n;
  if(yes!==(n%t===a))throw Error('Selfridge residue');
  count+=yes;
 }mult[count]++;
}
if(mult[0]||mult[1]!==23||mult[2]!==13)throw Error('Selfridge multiplicity');
console.log({uncovered:uncovered.length,first:uncovered[0],mult});
```
