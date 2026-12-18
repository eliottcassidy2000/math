# Adaptive flagged erasures in the 576-word six-chunk profile

The [static sharp budgets](https://github.com/eliottcassidy2000/math/blob/3db9de8f3e15a4ebe21ecf85860fb61a913fbaeb/research/gilbreath-six-chunk-two-and-three-erasure-exact-banks.md) query a fixed bank of prime names. With flagged erasures, permit the next prime name to depend on which earlier names were erased, with no repeat. It remains enough to halt on the first available proper veto. Using the same 62 survivors and exact prime masks, feedback gives these **constructive worst-case upper bounds**, and the stated ceilings are sharp at those budgets:
```
erasures                1     2     3
adaptive read budget    5     7     9
least usable ceiling   31    73    79
static optimum          6     9    14
```
In the capped banks at those respective ceilings the read budgets are optimal. The uncapped lower bound of five for one erasure is also exact.

## Why four reads cannot work for one erasure

Every all-no transcript (no available veto) must cover the entire universe when its un-erased prime masks are united. If the first read is erased, the three available reads must constitute one of the six known minimum triples. If none is erased through the first query, an adversary can erase the *last* read. Thus on the fully un-erased path the first three primes also form a minimum triple. Since all minimum triples contain 11, the first query cannot be 11. Let the first three be p,q,r. If just the second read is erased, a covering triple avoiding q and containing p must exist. If just the third read is erased, a covering triple containing p,q and avoiding r must exist. If just the first is erased, a covering triple avoiding p must exist.

Apply these conditions to the six triples {11,17,19}, {11,17,23}, {11,17,53}, {11,17,181}, {11,19,47}, {11,23,29}. The pair p,q must be shared by two triples, which forces it to be 11 together with one of 17,19,23. Since p≠11, q=11. Erasing q then makes covering impossible with the other three reads, a contradiction.

## Replay for the capped claims

Generate E and maps from the [uncapped factor replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md) up to function solve. Then run:

```js

function ad(B,e,cap){
const A=[...maps[0]].filter(([p])=>p<=cap).sort((a,b)=>pop(b[1])-pop(a[1])||a[0]-b[0]);
const memo=new Set();
function f(U,b,e,S){
 if(!U)return [];
 if(b<=e)return null;
 const key=[U,b,e,...S.slice().sort((a,b)=>a-b)].join();
 if(memo.has(key))return null;
 const C=A.filter(([p,m])=>!S.includes(p)&&(m&U)).sort((a,b)=>pop(b[1]&U)-pop(a[1]&U));
 if(C.slice(0,b-e).reduce((v,[,m])=>v+pop(U&m),0)<pop(U)){memo.add(key);return null;}
 if(b-e===1){const D=C.filter(([,m])=>(m&U)===U); if(D.length>=e+1)return D.slice(0,e+1).map(x=>x[0]);}
 else for(const [p,m] of C){
  const SS=[...S,p];const no=f(U&~m,b-1,e,SS);if(!no)continue;
  const erased=e?f(U,b-1,e-1,SS):[];if(erased)return [p,no,erased];
 }
 memo.add(key);return null;
}
return f(FULL,B,e,[]);
}

for(const [e,n,c] of [[1,5,31],[2,7,73],[3,9,79]]){
 const witness=ad(n,e,c);
 if(!witness||ad(n-1,e,c)||ad(n,e,c-1))throw Error('certificate');
}
```

States retain uncovered words U, remaining slots b, remaining erasures e and used prime names. Only the two continuations with a negative or erased report can need more tests. The sum of the largest b−e available cover sizes must cover U: the adversary can spend exactly e erasures. When b−e=1, there must be e+1 unused readings which each cover all remaining U, since the adversary can erase the first e. The returned list in this terminal case is queried in order. This finite read-bank optimization does not prove a prime-gap inequality.
