# Two Collatz Pell relays beyond 3137, and three primes that fold

The [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) continues to **37,643**, then **3,162,011**. The latter is the first prime that works uniformly without adding a new phase mark. Three earlier primes really have the needed order factor, but their square read identifies distinct exponent digits. This concerns the [actual shared length-32 pair](https://github.com/eliottcassidy2000/math/blob/f671ad9c63b6ff282cf53762a8ed17bcca8d123e/research/collatz-sharp-paired-square-join-horizon-32.md), not a Collatz descent proof.

## A reflection test, not just an order test

Write z=(6+√6)U^e with U=5+2√6 and norm z=30. At a good prime Q (all the tested primes are good), B is a unit-affine function of X², where X=(z+z̄)/2. Equal X² for z and w of the same norm is equivalent to w∈{z,−z,z̄,−z̄}: for equal X this is the quadratic with roots z and z̄, and for opposite X its negation. This works in the split ring too, by using the scalar polynomial for the first coordinate and then the two solutions for the second coordinate.

On an already marked progression e=e₀+Kj, put H=⟨U^K⟩ in the norm-one group at Q. The sign ambiguities ±z do not change an odd prime digit P when P divides |H|. Reflection folds different P digits **iff**
```
   (6−√6)/(6+√6) · U^(−2e₀)  ∈  {±1}H.
```
Indeed there is then a fixed reflection on exponent indices modulo P, j↦c−j, giving distinct digits except at its unique center. Otherwise the address identifies e mod P without knowing any new cofactor of the order. The test is a single exponentiation: the norm-one group is cyclic, so membership is equivalent to raising the displayed element to lcm(2,|H|) and getting 1.

## The two exact steps

* **Read the fine digit at 3137 using 37,643.** Of the smaller good primes congruent to ±1 mod 3137, 12,547 and 25,097 lack the order factor. At 37,643 the unit order is 6274=2·3137 and reflection is absent, even with only the parity of e fixed. The first live digit mod 3137² is affine in the next exponent digit since U^3138=(1,1786·3137) mod 3137² and XY is a unit. On the coarse cell B≡11 mod 3137, the zero fine digit (B≡11 mod 3137²) selects B≡14582 mod 37643 on either branch.
* **Read the fine digit at 37,643 using 3,162,011.** The first relay is regular too: U^6274=(1,1220084916) mod 37643². On fixing the coarse 37,643 address, the next fine digit is affine with a unit slope in the free 37643 exponent digit. The three earlier primes with a 37643 factor in the order are **225,859, 752,861 and 2,032,721**. They all fold on the two explicit surviving exponent progressions e₀+Kj detailed below, even after holding the earlier coarse addresses fixed. E.g. the first has only (37643+1)/2 addresses among 37643 fine digits. At 3,162,011 the order is 790503=21·37643; the reflection is absent even in the signed *full* orbit, so no new phase mark is needed. The order condition is necessary because j must have 37643 distinct values in the observed digit on the fixed coarse ray.

The rays used to rule out the smaller primes are e₀=1396758314638357 or 2226945034550680 and K=15472074946510848·7·29·523·3137. Both initial e₀ satisfy the exact original Pell seed congruence. The base period fixes the seed guards, and the four extra factors fix the active periods of the four coarse addresses. K is prime to 37643. Failure on either marked ray would already rule out a uniform single-prime relay; here the three failures occur on both.

To check minimality, scan only Q=2jP±1, certify each small prime by trial division, and test the order and signed orbit. Both new relays are regular at their own primes: U^790503=(1,4924063763827) mod 3162011². Regularity alone, however, did not distinguish the true relay from the three folds.

## Replay

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}

const isp=n=>{if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;};
function pp(v,n,Q){let u=[1n,0n];for(;n;n>>=1n,v=mul(v,v,Q))if(n&1n)u=mul(u,v,Q);return u;}
function seek(P,K,e){ const gcd=(a,b)=>b?gcd(b,a%b):a;
 const report=[];
 for(let k=2n;k<1000n;k+=2n)for(let sign of [-1n,1n]){
  const Q=k*P+sign;if(!isp(Q))continue;
  let N=pow(6n,(Q-1n)/2n,Q)===1n?Q-1n:Q+1n,ord=N,rem=N;
  if(N%P||pw(N/P,Q).join()==="1,0"){report.push([String(Q),0]);continue;}
  for(let d=2n;d*d<=rem;d++)if(rem%d===0n){while(rem%d===0n)rem/=d;while(ord%d===0n&&pw(ord/d,Q).join()==="1,0")ord/=d;}
  if(rem>1n)while(ord%rem===0n&&pw(ord/rem,Q).join()==="1,0")ord/=rem;
  let H=ord/gcd(K,ord);if(H%2n)H*=2n;
  let rho=mul([6n,-1n],[6n,-1n],Q).map(x=>mod(x*inv(30n,Q),Q));
  let refl=pp(mul(rho,pw((ord-2n*e%ord)%ord,Q),Q),H,Q).join()==="1,0";report.push([String(Q),String(ord),refl]);if(!refl)return report;
 }
 return report;
}

const K0=15472074946510848n, e1=1396758314638357n, e2=2226945034550680n;
const K=K0*7n*29n*523n;
const rows1=seek(3137n,K,e1), rows2=seek(37643n,K*3137n,e1), rows3=seek(37643n,K*3137n,e2);
assert(rows1.at(-1).join()==="37643,6274,false","first relay");
assert(rows2.at(-1).join()==="3162011,790503,false"&&JSON.stringify(rows2)===JSON.stringify(rows3),"second relay and both explicit phases");
assert(rows2.filter(x=>x[2]===true).map(x=>x[0]).join()==="225859,752861,2032721","earlier folds");
assert(pw(6274n,37643n**2n).join()==="1,1220084916","regularity at 37643");
assert(pw(790503n,3162011n**2n).join()==="1,4924063763827","regularity at 3162011");
console.log(rows1,rows2);
```
