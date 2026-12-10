# Brocard: independently checked 2.2 million more starting integers

Brocard holds for every prime start **3≤p≤70,500,002,200,000**, combining the [published Oppermann transfer](brocard_oppermann_transfer_and_RH_boundary_20261210.md) for p≤70,500,000,000,000 with a new direct check above that cutoff. The new check is stronger on its own segment: for each of the **68,923** prime starts, it certifies four distinct primes strictly between p² and even (p+1)². It does not find the successor prime q, which is unnecessary.

A separate recent Legendre computation gives a larger reported finite sector for **non-twins**. Distinguish the two scopes: neither proves Brocard for every start up to 10¹⁴.

## Exact witnesses in the extension

Check odd integers p in the specified range. Reject a p only by a proper small divisor or a failed Fermat congruence. This filter cannot remove any prime, and any false positives would only add work. An independent segmented sieve counted 65,837 primes in the first 2,100,000 integers and 3,086 in the final 100,000; both counts matched the congruence filter.

For the output prime N, use the progression N≡1 mod 210R with fixed prime R, taking R=2,200,000,009 on the first segment and 2,300,000,041 on the second. Both R are certified by trial division. The specialization below follows the same large-factor idea as [Sorenson and Webster’s use of the Brillhart–Lehmer–Selfridge test, §3.3](https://link.springer.com/article/10.1007/s40993-024-00589-4), but its short proof is included so that replay does not require an external primality library.

Assert 2N<R³ throughout the searched range. Let K=(N−1)/R and x=2^K mod N. If x^R≡1 mod N and gcd(x−1,N)=1, then x has order R modulo every prime factor of N. Therefore every prime factor of N is 1 mod R. If composite, N=(1+Ra)(1+Rb) with positive integers a,b; three prime factors are ruled out by N<R³. Now ab<R/2, so a+b≤ab+1<R. Hence in the division K=s+Rt with 0≤s<R, we must have s=a+b and t=ab. Rejecting a nonnegative perfect-square value of s²−4t proves N prime. There are no probabilistic primality acceptances.

The maximum fourth-witness offset was **120,039,037,288,170** in the first segment and **108,663,897,093,282** in the second, both less than 2p+1 throughout. All four increasing witnesses thus lie below (p+1)², hence below the next prime square. A run over the first 20,000 starts with the second progression also passed.

## How the November 2026 Legendre result transfers

[O’Neill, Kirkby, Astra and Fable, *A prime between every two consecutive 11/5-th powers*, Theorem 2 and §5.3](https://charlesponeill.com/maths-releases/legendre/legendre.pdf) report verifying Legendre for every integer cell start m≤10¹⁴. Their Theorem 2 is computational and does not need RH. They distinguish the full reported run from the public contiguous replay coverage through 70,500,002,100,000 and isolated extra ranges; the additional archive is private and the entire run has not been independently replayed.

If p≤10¹⁴−3 and its successor q satisfies q−p≥4, the four integer cells beginning at p,p+1,p+2,p+3 are contained in (p²,q²) and give four distinct primes by their Theorem 2. This is an inference from the report, not a replay of the private data. For odd prime starts the only other gap is 2, and Legendre alone gives just two witnesses there. The direct check above includes twin starts and uses neither the new Legendre run nor RH. The new [Clay status notice on Alpöge’s announced formally verified RH proof](https://www.claymath.org/news/millennium-prize-problems-update/) does not change this local four-witness bottleneck; the earlier conditional RH estimates concern gaps at a logarithmic scale, not these twin cells.

## Replay (Node.js; exact BigInt witnesses)

The returned fields are R, number of checked bases, maximum witness offset, maximum scanned progression positions, sum of offsets, and a rolling checksum of the witnesses. The three displayed lines are respectively the first full segment, the second full segment, and the additional overlap check.

```js
function pow(a,e,n){let x=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)x=x*a%n;return x}
function gcd(a,b){a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a}
function smallPrime(p){if(p<2||p%2===0)return p===2;for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return true}
const small=Array.from({length:2000},(_,p)=>p).filter(smallPrime), smallB=small.map(BigInt);
function check(N,R){
 const K=(N-1n)/R,s=K%R,t=K/R,D=s*s-4n*t;
 if(D>=0n){
  let z=BigInt(Math.floor(Math.sqrt(Number(D))));
  while(z*z>D)z--;while((z+1n)*(z+1n)<=D)z++;
  if(z*z===D)return false;
 }
 const x=pow(2n,K,N);
 return gcd(x-1n,N)===1n && pow(x,R,N)===1n;
}
function run(lo,hi,start){
 let r=start;while(!smallPrime(r))r++;
 const R=BigInt(r),M=210n*R;let tested=0,maxOffset=0n,maxScans=0,sum=0n,hash=0n;
 if(2n*(BigInt(hi)+2n)**2n>=R**3n)throw Error("range");

 for(let y=(lo%2?lo:lo+1);y<=hi;y+=2){
  if(small.some(s=>y%s===0))continue;
  const p=BigInt(y);
  if(pow(2n,p-1n,p)!==1n)continue;
  tested++;
  const L=p*p,U=(p+2n)**2n;
  let scans=0,hits=0;
  for(let N=((L-1n)/M+1n)*M+1n;N<U;N+=M){
   scans++;
   if(smallB.some(s=>N%s===0n))continue;
   if(!check(N,R))continue;
   let offset=N-L;sum+=offset;hash=(hash*1000003n+N)%1000000007n;
   if(maxOffset<offset)maxOffset=offset;
   if(++hits===4)break;
  }
  if(hits!==4)throw Error("short "+p);
  if(scans>maxScans)maxScans=scans;
 }
 return [r,tested,maxOffset.toString(),maxScans,sum.toString(),hash.toString()];
}
console.log(run(70500000000001,70500002100000,2200000000));
console.log(run(70500002100001,70500002200000,2300000000));
console.log(run(70500000000001,70500000020000,2300000000));
```

Expected returned values:

    [2200000009,65837,"120039037288170",260,"4326364026272071746","359515634"]
    [2300000041,3086,"108663897093282",225,"210912547307792682","379166691"]
    [2300000041,597,"87435421163370",182,"41560524931569906","658604295"]

The seminar’s [distinction between finite supply and cross-scale compatibility](https://app.slack.com/archives/C0CR5PHT4LR/p1796895490649609) is important here: a replayable block bridges a specific boundary, while the pointwise theorem still needs a uniform argument for prime-square windows with generating gap two.
