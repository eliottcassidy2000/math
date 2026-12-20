# A largest-prime-101 guard for the 15-gap q=13 template

Improves [the explicit 109 guard](https://github.com/eliottcassidy2000/math/blob/b40bbbf8858225a7424115f208a8987edcb61d7e/research/gauss-gilbreath-q13-small-explicit-consecutive-template-guard.md). The 2,3,5,7 guards leave 53 unmarked cells. Among settings of the primes through 97, one assignment covers 52 of them, leaving only offset 168. The unused prime 101 can hit it without hitting any mark. This yields 26 primes through 101; it does not prove optimality of either the number or the largest prime.

Here is the complete independent check (offset residue r means require x ≡ −r mod p):

```js
const A=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const G=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,12],[19,10],[23,16],[29,7],[31,26],[37,4],[41,24],[43,27],[47,30],[53,31],[59,7],[61,44],[67,40],[71,67],[73,2],[79,76],[83,74],[89,18],[97,4],[101,67]];
const x=91479309328925072960270413793532760243n,M=232862364358497360900063316880507363070n;
if(G.length!==26||G.reduce((a,[p])=>a*BigInt(p),1n)!==M)throw Error("M");
for(const [p,r] of G)if((x+BigInt(r))%BigInt(p))throw Error("CRT");
for(let u=0;u<=304;u++)if(G.some(([p,r])=>u%p===r)===A.includes(u))throw Error(u);
```

Verified all 305 positions. The new modulus is about 12.74% smaller than the prior explicit guard. This is a smaller certificate of compositeness at the 289 unmarked offsets in the progression. It still takes Dickson to infer that all 16 marked values are prime for some start, and there is no observed 13-output run here. The previously proved impossibility through 79 still applies.
