# The quartic alias switch needs eight intercept reads, or seventeen adaptive reads with one lie

Keep the marked quartic eight-core and its eight permitted new offset locations in the [joint alias-switch theorem](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md). An owner can be marked as duplicated, in which case its core class must be covered by one of the four base primes. Read one bit per chosen intercept: is there a single wheel checkpoint satisfying all requested marks? Every valid setting returns yes at every intercept. Work only with this 16-mark carrier; an intercept is a named physical read and cannot be repeated. The fifth-prime local coefficient at 7 is a permutation, so the effective intercept bank has 2,145 phases (a full wheel period has seven physically translated copies with the same bit).

| errors | fixed intercepts | adaptive intercepts |
|---|---:|---:|
| none | 8 | 8 |
| one wrong bit | 24 | 17 |

## Minimal conflicts partition the informative phases

For each of the eight owners there is a minimal bad setting consisting solely of its duplication and its own new offset. The false-report support of each such setting comprises exactly **15 effective phases**. These eight supports are pairwise disjoint. For the four left/right offset conflicts, the false-report support has **143 effective phases** each and contains the two owner-conflict supports of that opposite pair. The four larger supports are disjoint, and outside their union no minimal conflict is detected.

The precise first representatives of the eight owner supports, in owner order 0,2,6,8,30,32,36,38, are
`94,92,88,86,154,152,148,146`.
There are 15 choices within each support, so the exact number of phase-based minimum fixed no-error banks is 15^8 (unordered choices, one from each support). A full set of requests can fail some additional phases even beyond the union of the false-report supports of its minimal conflicts. We do not assume otherwise.

The [independent no-error census](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) agrees on eight and the exact bank count. The noisy bounds below are the new step.

## Proof of the read counts

With no errors, every owner support must be hit: testing the minimal setting for that owner agrees with a valid setting everywhere else. Conversely any invalid setting contains one of the twelve minimal conflicts, and every cross-pair conflict is detected by both associated owner supports. One per owner suffices, hence exactly eight. The lower bound also applies on the all-yes path of an adaptive verifier.

With one adversarial bit wrong, every fixed bank must hit each support at least three times: otherwise the report strings for a valid setting and for the associated minimal conflict have distance at most two, and a possible received string lies within one error of both. Three per owner work since every invalid setting has at least three genuine no answers and every valid one has zero.

For the adaptive upper bound, read two distinct phases per owner support. Zero reported no answers implies a valid setting. Two or more imply invalidity. If exactly one no is reported, any still-possible invalid setting must have a minimal owner conflict at that one support: its own two guaranteed no answers could be reduced to one by the lie, while a cross-pair conflict alone guarantees four no answers. The lie has been spent in either hypothesis (valid, or still-possible invalid). A fresh third read in that same support decides. This does not assume that other phases of an invalid setting return the same bit. For the lower bound, a purported 16-read adaptive verifier must on the all-yes path visit each owner support twice, or a minimal conflict is indistinguishable. Its last read is the second visit to one support. Make only this last answer no. A valid setting can fake it with one lie, and the minimal conflict in that support can follow the same transcript by lying once on the earlier visit. Thus 16 cannot suffice.

**With visible erasures as well.** With at most one wrong bit and at most e visibly erased replies, for 0≤e≤12 the fixed budget is exactly 8(e+3), and the adaptive budget is exactly 17+e. For fixed, concentrating all e erasures in one support leaves at least three retained reports there as the necessary distance test; taking e+3 per support attains this. For adaptive, count only retained reads in the preceding algorithm and skip erased phases; every support has enough fresh phases. The lower bound already holds when the adversary erases the first e answers, leaving the no-erasure decision problem with one lie and at most 16 further reads if the budget were 16+e. These are worst-case budgets, not assumptions that erasures are random.

## Exact phase replay

For each core-covering shift s, record the old-prime owner mask and the new-offset mask. At intercept b, retain only shifts with s−b in the local polynomial image at all five primes. A minimal conflict fails exactly when it is contained in none of those masks. The following independently computes which phases are in each support and certifies their inclusions. Decimal masks are only a compact way to record the twelve named conflicts.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015,T=2145,m=(a,p)=>(a%p+p)%p;
const I=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const H=Array.from({length:Q},(_,s)=>s).filter(s=>D.every(e=>P.some(p=>(s+e)%p===0))).map(s=>[s,D.reduce((a,e,i)=>a+(P.slice(0,4).some(p=>(s+e)%p===0)?1<<i:0),0)|(N.reduce((a,e,i)=>a+(P.some(p=>(s+e)%p===0)?1<<i:0),0)<<8)]);
const pairs=[...Array.from({length:8},(_,i)=>(1<<i)|(1<<(8+i))),...Array.from({length:4},(_,i)=>(1<<(8+i))|(1<<(12+i)))],ALL=(1<<pairs.length)-1;
const A=Array.from({length:T},(_,b)=>{
 const L=H.filter(([s])=>P.every((p,i)=>I[i].has(m(s-b,p)))).map(u=>u[1]);
 return pairs.reduce((a,k,i)=>a+(!L.some(v=>(v&k)===k)?1<<i:0),0);
});
const W=new Map(),counts=pairs.map(()=>0);
for(let b=0;b<T;b++){const a=A[b];if(!W.has(a))W.set(a,[]);W.get(a).push(b);for(let j=0;j<pairs.length;j++)counts[j]+=a>>j&1;}
const masks=[...W.keys()].filter(a=>a>0);
const dp=Array(ALL+1).fill(null);dp[0]=[];
for(let x=0;x<ALL;x++){if(dp[x]===null)continue;for(const a of masks){const y=x|a;if(y!==x&&(!dp[y]||dp[y].length>dp[x].length+1))dp[y]=dp[x].concat(W.get(a)[0]);}}
const max=Math.max(...A.map(x=>x.toString(2).replace(/0/g,"").length));
const min=dp[ALL];
const expected=[[512,113,2],[256,113,4],[2048,113,11],[1024,113,13],
[2056,15,86],[1028,15,88],[514,15,92],[257,15,94],
[2176,15,146],[1088,15,148],[544,15,152],[272,15,154]];
const d=masks.map(x=>[x,W.get(x).length,W.get(x)[0]]);
if(JSON.stringify(d)!==JSON.stringify(expected)||min.length!==8||
  counts.join()!=="15,15,15,15,15,15,15,15,143,143,143,143")throw Error();
```

This counts named wheel checks with whole-report faults. It gives no bound for unmarked prime runs.
