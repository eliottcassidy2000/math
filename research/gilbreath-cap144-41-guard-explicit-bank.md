# A 41-prime guard bank for the cap-144 twelve-site word

Combine the [proved lower bound of 40](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) with the bank below: the exact additional CRT guard minimum after 3,5,7 is within **40–41**. This improves the [42-prime upper certificate](https://github.com/eliottcassidy2000/math/blob/c058e7db09fe75033989f28a69abd64cb1c24ba4/research/heraclitus-gilbreath-cap144-42-prime-crt-guard-bank.md). No claim of consecutive prime occurrence is involved.

Running the published promotion/matching verifier at budget 41 finds 19 promotions and 22 residual guards. There are 43 uncovered sites after promotion: 21 disjoint matched pairs and one singleton at slot 158. Assign that singleton to the fresh prime 347, above the full span 341. This illustrates why a sharp certificate can require a singleton even when an earlier bank uses only nonsingletons; it is not a proof that a 41-prime all-nonsingleton bank is impossible.

Exact replay independent of the search:
```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], F=[[3,1],[5,4],[7,2]];
const U=Array.from({length:342},(_,i)=>i).filter(i=>!W.includes(i)&&!F.some(([p,h])=>i%p===h));
const B=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,5],[31,17],[37,4],[41,9],[43,38],[47,42],[53,47],[59,54],[61,3],[67,21],[71,4],[73,23],[83,77],[89,35],[127,4],[151,101],[103,40],[109,71],[137,108],[101,19],[157,4],[97,91],[241,56],[191,60],[181,95],[139,53],[223,68],[163,62],[79,43],[199,8],[347,158],[197,123],[107,58],[113,87],[131,16],[233,27]];
const isPrime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>1;};
const promoted=B.slice(0,19), residual=U.filter(x=>!promoted.some(([p,h])=>x%p===h));
if(B.length!==41||new Set(B.map(t=>t[0])).size!==41||U.length!==145||residual.length!==43||
   B.some(([p,h])=>!isPrime(p)||h<0||h>=p||W.some(x=>x%p===h))||
   U.some(x=>!B.some(([p,h])=>x%p===h)))throw Error("invalid bank");
const tail=B.slice(19);
if(tail.map(([p,h])=>residual.filter(x=>x%p===h).length).filter(n=>n===2).length!==21
   || residual.some(x=>tail.filter(([p,h])=>x%p===h).length!==1))throw Error("residual matching");
```
The [colored-matching gluing](https://github.com/eliottcassidy2000/math/blob/8132485654735bdc07cf71283e31a8408292ca11/research/gilbreath-two-hit-primes-matching-reduction-and-residue-cycle.md) retains the named prime at each pair; a mere residual site count would not certify that each of these 21 labels is available. CRT assigns start congruence −2h at each selected prime.
