# The minimum-span eight-site guard has an optimal prime cutoff of 113

Both [minimum-span induced eight-cycle placements](https://github.com/eliottcassidy2000/math/blob/28e0b33a32833afe72892070229f6f660747f678/research/weil-gilbreath-induced-eight-cycle-gap-span-pareto-front.md) need [26 additional CRT guards after 3,5,7](https://github.com/eliottcassidy2000/math/blob/8eee370ee704f5d071d1461508a870b432b24ee8/research/weil-gilbreath-min-span-eight-cycle-exact-26-crt-guards.md). For the placement starting (0,6,12,18), it is possible to use precisely the **26 smallest available primes**, from 11 through 113. Consequently 113 is the exact smallest possible largest guard, even if the number of guards is not fixed in advance. This same bank minimizes the **entire CRT modulus**, with the free holes and odd parity included. These are also optimal costs over the two minimum-span placements jointly; no separate optimum for the other placement is claimed here.

Use sites (0,6,12,18,101,125,155,173) and free holes (1,4,2) at primes (3,5,7). A hole r at odd prime p prescribes the prime start to be congruent to −2r mod p. The following are the additional (p,r) pairs:
```
[[11,3],[13,1],[17,7],[19,14],[23,8],[29,21],[31,17],[37,5],[41,15],[43,38],[47,21],[53,26],[59,4],[61,35],[67,16],[71,16],[73,25],[79,32],[83,57],[89,78],[97,20],[101,60],[103,62],[107,45],[109,11],[113,95]]
```
All 73 residual sites are blocked and all eight marks are kept. Including the odd start condition, the unique starting class from this particular bank is
```
start ≡ 26252242253189462831786027895227631979026505837
  mod   31610054640417607788145206291543662493274686990.
```
The modulus is the product of the first 30 primes. The representative is for this explicit bank; no optimality in the representative itself is asserted.

The lower argument is independent of the exhibited search order: any valid bank has at least 26 distinct extra prime factors, so its largest is at least the 26th allowable prime and its product is at least that of the first 26. The bank attains both. This separates prime cutoff and product from the general situation in the [cap-144 fixed-branch comparison](https://github.com/eliottcassidy2000/math/blob/ff311eda914c6b01252886ff5ec057add9986fbc/research/gilbreath-cap144-42-guard-cutoff-and-crt-modulus-reduction.md), where the objectives do not come with a common coordinatewise witness.

The relevant atlas moves are preserving the [actual seam sites](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md), charging the [owned prime](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md), and checking the [finite prime-mask cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md). This is conditional preblocking, not evidence that the eight marked sites are prime on the class.

## Direct check

```js
const S=[0,6,12,18,101,125,155,173], F=[[3,1],[5,4],[7,2]], B=[[11,3],[13,1],[17,7],[19,14],[23,8],[29,21],[31,17],[37,5],[41,15],[43,38],[113,95],[67,16],[79,32],[89,78],[101,60],[83,57],[59,4],[61,35],[71,16],[97,20],[53,26],[107,45],[109,11],[103,62],[47,21],[73,25]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=Array.from({length:106},(_,i)=>i+8).filter(prime);
if(P.length!==26 || B.length!==26 || !P.every(p=>B.some(([q])=>p===q)))throw Error('primes');
const G=[...F,...B];
if(G.some(([p,r])=>S.some(i=>i%p===r)))throw Error('mark');
for(let i=0;i<=173;i++)if(!S.includes(i)&&G.every(([p,r])=>i%p!==r))throw Error('uncovered');
let a=1n,m=2n;
for(const [p,r] of G){const q=BigInt(p),t=BigInt((p-2*r%p)%p);
 while(a%q!==t)a+=m; m*=q;}
if(a!==26252242253189462831786027895227631979026505837n||m!==31610054640417607788145206291543662493274686990n)throw Error('CRT');
```
