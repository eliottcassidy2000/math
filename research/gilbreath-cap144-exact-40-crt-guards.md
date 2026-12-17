# Exactly 40 additional CRT guards for the cap-144 twelve-site word

The [rainbow-matching lower bound](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) rules out 39 further primes. Here is a 40-prime cover, proving the minimum exactly. The cap-144 modular word is unique up to reversal; the certificate transports under reversal by sending a blocked residue r to 341−r modulo its prime.

After the forced 3, 5, 7 classes, the first 17 additional guards cover 99 of the 145 residual sites. The other 23 guards cover the 46 remaining sites in disjoint pairs, with no singleton guard, no repeated prime and no prime above 313. This is why no spare pair capacity is needed. The underlying search used the two-stage exact normal form from the lower-bound note, but only the physical certificate below is needed for the upper bound.

Each pair [p,r] imposes start ≡ −2r mod p. Their simultaneous progression has modulus equal to the product of 43 distinct primes (258 bits). For sufficiently large starts the intervening odd sites are composite; the twelve marked offsets still need to yield primes simultaneously.

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341];
const F=[[3,1],[5,4],[7,2]];
const active=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,17],[37,4],[41,38],[43,38],[47,37],[53,47],[61,3],[67,21],[71,42],[79,53],[89,35]];
const pairs=[[149,96],[97,95],[191,60],[113,108],[137,63],[173,87],[197,123],[151,146],[131,16],[157,101],[83,75],[59,6],[181,71],[103,77],[73,27],[101,64],[127,61],[313,5],[107,62],[109,13],[139,68],[277,8],[199,92]];
const P=[...F,...active,...pairs];
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const holes=Array.from({length:342},(_,i)=>i).filter(i=>!W.includes(i));
const remain=holes.filter(i=>![...F,...active].some(([p,r])=>i%p===r));
const matched=pairs.map(([p,r])=>remain.filter(i=>i%p===r));
if(P.length!==43||new Set(P.map(([p])=>p)).size!==43||
   P.some(([p,r])=>!prime(p)||W.some(i=>i%p===r))||
   remain.length!==46||matched.some(a=>a.length!==2)||new Set(matched.flat()).size!==46||
   holes.some(i=>P.every(([p,r])=>i%p!==r)))throw Error("certificate");
```

This closes the modular preblocking budget, not the existence of an actual induced twelve-cycle on consecutive primes. By Dickson's conjecture the admissible progression with these fixed blockers would give actual examples.
