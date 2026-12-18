# The six-chunk veto bank: sharp two-prime deficit and named-shore overlap

Use the exact 62 wheel survivors, factored into 1,247 useful prime masks by the [uncapped six-chunk replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md). Retain which shore contains each proper composite veto.

**Exactly two unordered prime pairs veto 60 of the 62 words, and no pair vetoes more.** Pair {11,17} misses starts 25787299259 and 60535612859. Pair {11,23} misses 60166604219 and 62361732539. Their escape sets are disjoint. Among all pairs of primes, the uniquely strongest pair for assigning *different primes to the two different shores* is {11,19}, which can do so for 24 words. This is not either of the strongest pooled pairs.

For the six covering triples the exact counts are:

| Bank | Fault-tolerant: two different available primes | Both shores, allowing the same prime | Both shores, requiring distinct primes |
|---|---:|---:|---:|
| 11,17,19 | 47 | 40 | 37 |
| 11,17,23 | 51 | 35 | 34 |
| 11,17,53 | 40 | 31 | 29 |
| 11,17,181 | 35 | 27 | 25 |
| 11,19,47 | 40 | 34 | 31 |
| 11,23,29 | 45 | 30 | 28 |

Thus the best of the minimum-size veto banks changes with the fault model: {11,17,23} is strongest against losing a named prime, while {11,17,19} is strongest for independent certificates on the two shores. Prime multiplicity and shore multiplicity are different registers.

## Exact replay extension

After building E, maps, and pop from the cited replay, run:
```js
const triples=[[11,17,19],[11,17,23],[11,17,53],[11,17,181],[11,19,47],[11,23,29]];
const B=(s,p)=>maps[s].get(p)??0n;
const both=(p,q)=>(B(1,p)&B(2,q))|(B(1,q)&B(2,p));
let K=0,C=0,X=[],Y=[];
const A=[...maps[0].keys()].sort((a,b)=>a-b);
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const p=A[i],q=A[j],m=B(0,p)|B(0,q), k=pop(m), c=pop(both(p,q));
 if(k>K){K=k;X=[];}if(k===K)X.push([p,q,E.filter((_,l)=>!(m&(1n<<BigInt(l))))]);
 if(c>C){C=c;Y=[];}if(c===C)Y.push([p,q]);
}
if(K!==60||C!==24||X.length!==2||Y.length!==1)throw Error('pair census');
const ans=triples.map(([p,q,r])=>[
 pop((B(0,p)&B(0,q))|(B(0,p)&B(0,r))|(B(0,q)&B(0,r))),
 pop((B(1,p)|B(1,q)|B(1,r))&(B(2,p)|B(2,q)|B(2,r))),
 pop(both(p,q)|both(p,r)|both(q,r))
]);
if(JSON.stringify(ans)!=='[[47,40,37],[51,35,34],[40,31,29],[35,27,25],[40,34,31],[45,30,28]]')throw Error('triple census');
```
All statements concern this fixed finite obstruction, not Gilbreath's conjecture or the Hardy–Littlewood asymptotic.

## Sharp one-erasure bank

To survive losing any one chosen prime label, every word must be vetoed by two distinct selected primes. The exact minimum, with no cap on primes, is **six**. The smallest possible maximum prime is **31**, attained uniquely at that ceiling by {11,17,19,23,29,31}.

The replay below starts from the same E, maps, FULL, pop. Branch on a word whose present multiplicity is less than two and add an unused prime covering it. The sum of the largest k remaining gains on unfinished words upper bounds the number of unmet incidence requirements that k additional primes can supply. No dominance pruning is used, since distinct prime names matter to redundancy.

```js
function twice(cap,K) {
 const A=[...maps[0]].filter(([p])=>p<=cap);
 const by=E.map((_,i)=>A.filter(([,m])=>m&(1n<<BigInt(i))));
 const seen=new Set();
 function go(one,two,taken){
  if(two===FULL)return taken;
  const k=K-taken.length;if(!k)return null;
  const key=taken.slice().sort((a,b)=>a-b).join(',');
  if(seen.has(key))return null;seen.add(key);
  const unmet=FULL^two;
  const gains=A.filter(([p])=>!taken.includes(p)).map(([,m])=>pop(m&unmet)).sort((a,b)=>b-a);
  if(pop(FULL^one)+pop(unmet)>gains.slice(0,k).reduce((a,b)=>a+b,0))return null;
  let B=null;
  for(let i=0;i<E.length;i++){
   const h=1n<<BigInt(i);if(two&h)continue;
   const C=by[i].filter(([p])=>!taken.includes(p));
   if(C.length<((one&h)?1:2))return null;
   if(!B||C.length<B.length)B=C;
  }
  B.sort((a,b)=>pop(b[1]&unmet)-pop(a[1]&unmet));
  for(const [p,m] of B){const r=go(one|m,two|(one&m),[...taken,p]);if(r)return r;}
  return null;
 }
 return go(0n,0n,[]);
}
if(twice(Infinity,5)!==null || twice(30,6)!==null || !twice(31,6))throw Error('erasure census');
if([...maps[0].keys()].filter(p=>p<=31).sort((a,b)=>a-b).join()!=='11,17,19,23,29,31')throw Error('uniqueness');
```
