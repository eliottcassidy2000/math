# An optimal 40-guard cap-144 bank using primes only up to 233

The [40-guard minimum](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md) can be attained with **no prime above 233**, improving the previous optimal-count bank's cutoff of 313. This also uses fewer guards and a lower cutoff than the [42-prime bank with cutoff 251](https://github.com/eliottcassidy2000/math/blob/ff311eda914c6b01252886ff5ec057add9986fbc/research/gilbreath-cap144-42-guard-cutoff-and-crt-modulus-reduction.md). The [fixed old first-stage obstruction](https://github.com/eliottcassidy2000/math/blob/a9d3265536faf022e187c58bce7e9175977f0059/research/hardy-gilbreath-cap144-fixed-stage-no-hyperedge-completion.md) still holds: the improvement needs a new first stage, not a better matching on its old residual set.

The new bank uses **18 promoted guards** covering 101 of the 145 live sites; the other 22 pair the remaining 44 exactly, with no singleton. The full progression modulus (including the three forced primes) is 257 bits, about 1.8077 times smaller than the original 258-bit 40-prime construction. This does not claim global optimality of the largest prime or the modulus; it is a verified improvement at the optimal number of guards.

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], F=[[3,1],[5,4],[7,2]], bank=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,6],[37,4],[41,19],[43,38],[47,16],[53,47],[59,23],[61,3],[67,21],[71,42],[79,53],[89,35],[127,4],[149,96],[137,123],[73,27],[83,37],[113,108],[101,5],[97,48],[109,71],[157,95],[139,19],[181,146],[103,85],[199,77],[163,62],[193,122],[223,8],[151,92],[107,58],[191,75],[233,87],[131,16]];
const P=[...F,...bank], X=Array.from({length:342},(_,x)=>x).filter(x=>!W.includes(x)&&F.every(([p,r])=>x%p!==r));
const Y=X.filter(x=>bank.slice(0,18).every(([p,r])=>x%p!==r));
const edges=bank.slice(18).map(([p,r])=>Y.filter(x=>x%p===r));
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
if(X.length!==145||Y.length!==44||bank.length!==40||edges.some(e=>e.length!==2)||
   new Set(edges.flat()).size!==44||new Set(P.map(([p])=>p)).size!==43||
   Math.max(...P.map(([p])=>p))!==233||P.some(([p,r])=>!prime(p)||W.some(x=>x%p===r))||
   X.some(x=>bank.every(([p,r])=>x%p!==r))||P.reduce((q,[p])=>q*BigInt(p),1n).toString(2).length!==257)
  throw Error("certificate");
```

As before, the congruences make the intervening sites composite for sufficiently large starts in the progression; simultaneous primality at the marked offsets is a separate requirement.
