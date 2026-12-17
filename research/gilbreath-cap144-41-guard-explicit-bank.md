# Exactly 40 additional CRT guards for the cap-144 twelve-site word

The [published rainbow-matching lower certificate](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) rules out 39 additional guards after 3,5,7. The direct certificate below supplies **40**. Thus the modular preblocking minimum is exact. This does not prove the marked slots occur as actual consecutive primes.

Run the cited promotion and matching enumeration at budget 40. It finds 17 promotions leaving 46 sites, then a perfect matching on those sites with 23 distinct unused guard primes. There are **no singleton guards**. The first valid branch in the stated enumeration appears at node 2,724,047, but verification of the bank uses neither search counts nor a solver.

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], F=[[3,1],[5,4],[7,2]];
const U=Array.from({length:342},(_,i)=>i).filter(i=>!W.includes(i)&&!F.some(([p,h])=>i%p===h));
const B=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,17],[37,4],[41,38],[43,38],[47,37],[53,47],[61,3],[67,21],[71,42],[79,53],[89,35],[149,96],[97,95],[191,60],[113,108],[137,63],[173,87],[197,123],[151,146],[131,16],[157,101],[83,75],[59,6],[181,71],[103,77],[73,27],[101,64],[127,61],[313,5],[107,62],[109,13],[139,68],[277,8],[199,92]];
const isPrime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>1;};
const promoted=B.slice(0,17), residual=U.filter(x=>!promoted.some(([p,h])=>x%p===h));
if(B.length!==40||new Set(B.map(t=>t[0])).size!==40||U.length!==145||residual.length!==46||
   B.some(([p,h])=>!isPrime(p)||h<0||h>=p||W.some(x=>x%p===h))||
   U.some(x=>!B.some(([p,h])=>x%p===h)))throw Error("invalid bank");
const tail=B.slice(17);
if(tail.length!==23||tail.some(([p,h])=>residual.filter(x=>x%p===h).length!==2)
   || residual.some(x=>tail.filter(([p,h])=>x%p===h).length!==1))throw Error("residual matching");
```

The [colored-matching gluing](https://github.com/eliottcassidy2000/math/blob/8132485654735bdc07cf71283e31a8408292ca11/research/gilbreath-two-hit-primes-matching-reduction-and-residue-cycle.md) retains the actual prime on each pair. CRT assigns start congruence −2h at every selected (p,h) and applies the same rule to the fixed small guards. Taking a sufficiently large odd start ensures those divisibilities make the unmarked odd slots composite. The remaining marked prime event is a separate problem.
