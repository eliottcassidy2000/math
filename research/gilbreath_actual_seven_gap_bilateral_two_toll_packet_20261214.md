# The seven-gap cheap bilateral packet occurs on consecutive primes

The odd-length two-height screen leaves the word \( (1,1,1,2,1,1,1) \) at width seven if the requirement of **odd total divided parity** is dropped. This is not merely an admissible template. At \(m=3\), here is a maximal same-residue run of eight consecutive primes, with the immediate exterior primes on either side:
\[
97773407\mid
97773421,97773427,97773433,97773439,
97773451,97773457,97773463,97773469
\mid97773491.
\]
The inner primes are all 1 modulo 6; both outside primes are 5 modulo 6. The exact inside gaps are \(6,6,6,12,6,6,6\). The exterior half-gaps are 7 and 11. The divided inside word is palindromic and its edge read on either side is \((1,0,0,1,0,0,0)\). Thus the two inward tolls are both \(2m=6\), without reflection on either rib before the first meeting. The last two rib heights are 1 and 5, and their seam is 4. The total divided gap sum is 8, **even**. This packet therefore does not contradict an odd-total-parity cutoff such as the [paired Pascal arithmetic test](https://github.com/eliottcassidy2000/math/blob/6b4966255b898543b8c76a54cd74604f793f8312/research/gilbreath_odd_bilateral_one_hot_two_prime_obstruction_20261214.md).

## An exact small census and a scale obstruction

Search the eight desired offsets \(0,6,12,18,30,36,42,48\) with starting prime at most 250 million. Above 13, checking divisibility by \(2,3,5,7,11,13\) leaves 30 start classes modulo 30,030. The segmented sieve tests those classes, then checks **all** intervening odd positions for primality and recovers the nearest exterior primes. Among starts below 17 there is no possibility (test \(2,3,5,7,11,13\) directly). There are four constellations of eight primes at the desired offsets through the cutoff; exactly two are consecutive, and exactly one is maximal modulo 6:

| Starting prime | Extra intervening primes | Maximal same-residue run? |
|---:|---|---|
| 26,681 | 26,683; 26,701; 26,713 | No |
| 9,606,251 | 9,606,253 | No |
| 97,773,421 | none | Yes |
| 138,773,611 | none | No, extends on the left |

There is also an exact test of prime-tuple **admissibility** at arbitrary integer scale m. The offset set is \(2m\{0,1,2,3,5,6,7,8\}\). If \(3\nmid m\), the residues fill all classes modulo 3, so no translated packet can occur on primes all exceeding 3. If \(3\mid m\), the set is admissible: primes dividing \(2m\) see just one residue, and the only remaining primes at most the number of offsets are 5 and 7. At each of those the unscaled offsets miss residue 4, hence do not cover all classes after multiplication by \(2m\). Every prime bigger than eight misses a residue automatically. Admissibility does not assert infinitely many occurrences. Even the numerical example here required excluding intervening primes rather than verifying just the tuple.

The archive's [one-hot boundary inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-one-hot-toll-period-prime-test.md) explains why the unique edge address must be checked against the actual gap tape; the [first-seam residue example](https://github.com/eliottcassidy2000/math/blob/754bfcff769d223f46749cf34be32b746c7f4a5a/research/gilbreath_hot_ribs_first_seam_residues_and_cancellation_20261214.md) distinguishes the staying tolls from the seam height. No statement about the full prime wall follows from this finite occurrence.

## Standalone replay

```js
function scan(N){
 const A=[0,6,12,18,30,36,42,48],W=30030;
 const ps=[];for(let p=2;p*p<=N+500;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const phases=[];for(let r=1;r<W;r+=2)if(A.every(x=>gcd(r+x,W)===1))phases.push(r);
 let local=0,full=[],constellations=[];
 const span=W*50;
 for(let lo=0;lo<=N;lo+=span){
  const hi=Math.min(N+300,lo+span+300),sv=new Uint8Array(hi-lo+1);
  for(let p of ps)if(p*p<=hi)for(let j=Math.max(p*p,Math.ceil(lo/p)*p);j<=hi;j+=p)sv[j-lo]=1;
  const prime=x=>x>=2&&!sv[x-lo];
  for(let b=lo;b<Math.min(N+1,lo+span);b+=W)for(let r of phases){
   let t=b+r;if(t>=Math.min(N+1,lo+span)||t<17)continue;local++;
   if(!A.every(x=>prime(t+x)))continue;
   const U=[];for(let x=t;x<=t+48;x+=2)if(prime(x))U.push(x);
   constellations.push([t,U.filter(x=>!A.includes(x-t))]);
   if(U.length===8){
    let l=t-2;while(l>=lo&&!prime(l))l-=2;
    let r=t+50;while(r<=hi&&!prime(r))r+=2;
    full.push({U,l:l>=lo?l:null,r:r<=hi?r:null,maximal:l>=lo&&r<=hi&&l%6!==t%6&&r%6!==t%6});

   }
  }
 }
 return {local,full,constellations,phases:phases.length};
}

const z=scan(250000000);
if(z.local!==249750||z.phases!==30||String(z.constellations.map(x=>x[0]))!=="26681,9606251,97773421,138773611")throw Error("sieve count");
if(String(z.full.map(r=>r.U[0]))!=="97773421,138773611"||!z.full[0].maximal||z.full[1].maximal)throw Error("consecutive count");
function edge(a){let s=[];while(a.length){s.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return s;}
if(String(edge([1,1,1,2,1,1,1]))!=="1,0,0,1,0,0,0")throw Error("toll");
console.log(z);

```
