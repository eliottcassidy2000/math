# Sierpiński 78,557: exact bounded covering audit

An odd k is a Sierpiński number if k·2^n+1 is composite for every positive n. Selfridge's seven-prime covering proves 78,557 is one. The [PrimeGrid Seventeen or Bust project](https://www.primegrid.com/forum_thread.php?id=1647&nowrap=true) lists five open smaller candidates: 21,181; 22,699; 24,737; 55,459; 67,607. In particular 10,223 is not open: [PrimeGrid's confirmed 2016 result](https://www.primegrid.com/download/SOB-31172165.pdf) gives a prime at n=31,172,165. This note does not find a smaller Sierpiński number or prove unrestricted minimality.

## Covering graph and exhaustive range

A finite bank of odd primes defines a bipartite residue-cover graph: vertices on the right are n mod L; a prime on the left may cover all residues satisfying k≡−2^(−n) mod p. If L is a multiple of the prime's order of 2, this incidence is well defined. Conversely that order divides L if and only if p divides 2^L−1. Therefore for fixed L and k, the union of neighborhoods of **all** prime factors of 2^L−1 dominates the right shore exactly when some allowed prime bank can dominate it. If every residue is covered one must still check the selected divisor is proper; failure of graph coverage is already a valid obstruction.

Exact search of all 3,063,762 (L,k) pairs with 1≤L≤78 and k positive odd at most 78,557 gives precisely (36,78557) and (72,78557). Thus **no smaller odd k has a prime covering whose order LCM is at most 78**. The two hits are the same known cover, repeated at a multiple of its least period. This extends the archive's [earlier covering-clock analysis](https://github.com/eliottcassidy2000/math/blob/309142182b0fc0f4689399749da4dd0e450faaf7/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md) by applying the complete prime bank at each period to the entire lower k range.

The covering primes are 3,5,7,13,19,37,73, with periods 2,4,3,12,18,36,9 and phases 0,1,1,11,15,27,3, respectively. Their residues cover all 36 positions; each is smaller than any term in the sequence. The full eligible bank adds 109. For the five unresolved candidates, the full period-36 bank leaves respectively these uncovered residue classes: {8,20,32}, {10}, {7,19,31}, {10,22}, {23,27,35}. These are not prime witnesses; they are exponent classes that this entire bank cannot cover.

## Dependency-free exact replay

Pollard rho only proposes factors; the product and primality of the factors are separately checked. All tested inputs are below 2^78, below the first strong pseudoprime to the twelve prime bases used here, by [Sorenson–Webster](https://arxiv.org/abs/1509.00864). Thus the check is deterministic in this stated range. Node:

```js
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(a,e,n){let r=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)r=r*a%n;return r}
function prime(n){
 if(n<2n)return false;
 if(n>=318665857834031151167461n)throw Error('outside deterministic range');
 for(const p of bases)if(n%p===0n)return n===p;
 let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 for(const a of bases){let x=pow(a,d,n);if(x===1n||x===n-1n)continue;
  let pass=false;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n){pass=true;break;}}
  if(!pass)return false;
 }
 return true;
}
function factors(n,out){
 if(n===1n)return;
 for(const p of bases)if(n%p===0n){out.push(p);return factors(n/p,out);}
 if(prime(n)){out.push(n);return;}
 for(let c=1n;;c++){
  let x=2n,y=2n,g=1n;const f=x=>(x*x+c)%n;
  for(let i=0;i<400000&&g===1n;i++){
   x=f(x);y=f(f(y));g=gcd(x>y?x-y:y-x,n);
  }
  if(g>1n&&g<n){factors(g,out);factors(n/g,out);return;}
 }
}
let cases=0,hits=[],open=[21181n,22699n,24737n,55459n,67607n],missing36,bank36;
for(let L=1;L<=78;L++){
 const limit=(1n<<BigInt(L))-1n,F=[];
 factors(limit,F);
 if(F.reduce((a,b)=>a*b,1n)!==limit||F.some(p=>!prime(p)))throw Error("factor verification");
 const primes=[...new Set(F)].sort((a,b)=>a<b?-1:1);
 const bank=primes.map(p=>{
  let t=1n, inv=(p+1n)/2n;const M=new Map();
  for(let n=0;n<L;n++){
   const residue=(p-t)%p;
   M.set(residue,(M.get(residue)??0n)|(1n<<BigInt(n)));
   t=t*inv%p;
  }
  if(t!==1n)throw Error("not a period");
  return [p,M];
 });
 const covered=k=>bank.reduce((v,[p,M])=>v|(M.get(k%p)??0n),0n);
 if(L===36){bank36=primes.map(String);missing36=open.map(k=>Array.from({length:L},(_,n)=>n).filter(n=>!(covered(k)&(1n<<BigInt(n)))));}
 for(let k=1n;k<=78557n;k+=2n){cases++;if(covered(k)===limit)hits.push([L,Number(k)]);}
}
console.log({cases,hits,bank36,missing36});
```
