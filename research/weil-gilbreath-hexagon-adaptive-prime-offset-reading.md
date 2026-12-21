# Adaptive prime-offset reading in the arithmetic hexagon

Extend [the four-site fixed minimum](https://github.com/eliottcassidy2000/abstract-structures/blob/7f5637f4fa9c021b43bdd16510b64e14f89ea003/concepts/marked-path-jet-comparison/gilbreath-hexagon-four-prime-site-minimum.md). The hidden word is one of the six accepted tapes. We read a named prime position relative to its root; we know the root, the indexing, and the six-tape promise. There are exactly four nonconstant sites, 3, 4, 6 and 7, in one-based prime indexing. Under at most t false reports, a site may be read more than once. Only the third label 1 or 2 is sought.

* The fixed bank needs exactly 8t+4 reports for every t≥0.
* The adaptive bank needs exactly 3,6,10,13,17,20,24,27,31,34,38 at t=0,…,10 respectively. This is an exact finite decision computation. The pattern floor(7t/2)+3 is **not proved beyond t=10**.
* Without lies the optimal worst case is three queries and the optimal uniform mean is 8/3.

## Fixed bank and noiseless tree

For every one of the four nonconstant sites, there is an opposite-label pair which differs only there. Two centered Hamming balls of radius t intersect iff the centers are at distance at most 2t. Consequently each site must be read at least 2t+1 times. Reading each that many times suffices by independent majorities.

The noiseless tree reads site 3 first. If its offset is 18, site 7 distinguishes the two possibilities. Otherwise read site 4 and then site 6. This has two leaves of cost two and four of cost three. For a lower bound, every nonconstant query cuts the six tapes into a 2-set and a 4-set. Each 2-set contains both labels. Every 4-set in these first-query branches needs two more queries in the worst case: the second query either fails to split it or leaves a mixed branch, as witnessed by a pair differing only in another named site. For the optimal mean, the exact subtree recurrence in the replay sums queried depths over all hypotheses, and gives 16 across the six tapes.

```
offsets at sites 3,4,6,7    label
10 22 36 46               1
10 22 40 42               2
10 18 36 46               2
10 18 40 46               1
18 22 40 42               1
18 22 40 46               2
```

## Exact noise replay

For each hypothesis keep its distance from the reported transcript, clipped at t+1. The state is won when no pair of opposite labels survives, including the case of an impossible transcript. A query wins iff **both** binary outcomes win with one fewer read. Reports outside the two possible values for a site increase every hypothesis’s distance, and are dominated by either in-alphabet report. Constant sites are useless: their truthful answer leaves every hypothesis unchanged, so they cannot improve worst-case reads. This makes the recursion exact both as strategy and lower bound, without an independence assumption. It is a named-output distinction, not the cost of recovering the whole tape; it applies to the finite six-tape promise, not to prime existence.

```js
const tapes=[{"x":[0,6,10,22,28,36,46,52,60,66,78],"z":1,"i":0,"j":0},{"x":[0,6,10,22,28,40,42,52,60,66,78],"z":2,"i":0,"j":1},{"x":[0,6,10,18,28,36,46,52,60,66,78],"z":2,"i":1,"j":0},{"x":[0,6,10,18,28,40,46,52,60,66,78],"z":1,"i":1,"j":2},{"x":[0,6,18,22,28,40,42,52,60,66,78],"z":1,"i":2,"j":1},{"x":[0,6,18,22,28,40,46,52,60,66,78],"z":2,"i":2,"j":2}];
function budget(E,t){const T=[2,3,5,6],Q=T.map(j=>[...new Set(E.map(e=>e.x[j]))]);const memo=new Map;
function f(a,n){const k=a.join()+":"+n;if(memo.has(k))return memo.get(k);
let labels=new Set(a.flatMap((d,i)=>d<=t?[E[i].z]:[]));if(labels.size<=1)return true;if(!n)return false;
const ans=T.some((j,c)=>Q[c].every(b=>f(a.map((d,i)=>Math.min(t+1,d+ +(E[i].x[j]!==b))),n-1)));
memo.set(k,ans);return ans;
}for(let n=0;n<=4*(2*t+1);n++)if(f(Array(6).fill(0),n))return n;}
const ans=Array.from({length:11},(_,t)=>budget(tapes,t));
if(ans.join()!=="3,6,10,13,17,20,24,27,31,34,38")throw Error(ans);
```

Uniform no-lie mean replay:

```js
function cost(S){
 if(S.every(i=>tapes[i].z===tapes[S[0]].z))return 0;
 let best=Infinity;
 for(const j of [2,3,5,6]){
  const P=[...new Set(S.map(i=>tapes[i].x[j]))];
  if(P.length<2)continue;
  const c=S.length+P.reduce((z,v)=>z+cost(S.filter(i=>tapes[i].x[j]===v)),0);
  best=Math.min(best,c);
 }
 return best;
}
if(cost([0,1,2,3,4,5])!==16)throw Error("mean");
```
