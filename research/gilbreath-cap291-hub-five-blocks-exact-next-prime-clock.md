# The 108-word hub exposes only 144 obligatory endpoint reads, but sharply bounds the next-prime clock

Build on the [common-hub cycle census](https://github.com/eliottcassidy2000/math/blob/826d83ee1e745c07aa86e1724ff95e45ec284236/research/gilbreath-cap291-cycle-spectrum-and-one-hub.md) and [symmetric return gauge](https://github.com/eliottcassidy2000/math/blob/34d11b31e02a438b1ae0af3c2fa379cad1afbaa6/research/gilbreath-symmetric-return-gauge-and-exact-shortest-cycles.md). At heights (15,162), choose hub 5092 in the cap-291 wheel through 13. The 108 first-return words factor into **five independent choice blocks of sizes 3,3,2,2,3**. They have **144 common physical endpoint offsets** and **221 in their union**, including both start and end. This gives an exact next-prime test independent of how the routes were enumerated.

## Regenerate the five blocks rather than treating 108 as an opaque alphabet

Every first return has the same duration and advance. If a modular state is common to all first returns, fix a suffix from that state to the hub. Concatenating it with any prefix must give a first return because deleting the hub yields a DAG. The duration and physical advance of all prefixes to the marked state are consequently the same; the same argument works for a state reached on only some returns. The ordered common-state list has 69 entries (the nine contracted marks and 60 deterministic states). The nontrivial blocks between consecutive marks have (pair duration, advance, number of choices)
```
(6,3900,3), (6,3900,3), (4,2640,2), (4,2640,2), (6,3900,3).
```
Every route is a unique choice of one segment in each, with deterministic pieces in between. Equal shift across each block is essential: it permits replacement without changing any later endpoint reference. This is an exact instance of [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md), not independent optimization of offsets.

The offset multiplicities in the 108 complete words are:
```
offset occurs in         36    54    72    108  routes
number of offsets         33    20    24    144
```
The total weighted count is 108·181, as expected for 180 half-gaps. This is the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) principle: preserve block lengths and common endpoint marks, not just transition compatibility.

## Exact next-prime survival, including the large-prime law

Let O_i be the physical offset sets of segment i, over its available choices, measured from the named hub. For a hub start residue r mod p define f_p(r) as the product over segments of the number of choices none of whose offsets hit −r mod p. This is the exact count of allowed physical return words, not merely a sum of separate tests. After m returns the total route count at *that fixed start* is ∏_(j=0..m−1) f_p(r+60060j). The first new prime permitting any complete return is **29**, with one hub class and exactly 12 words there. Through 23 none permit even one return. The first prime permitting **two successive returns** is **61** (43,53,59 permit just one, and 47 none). These are independent added-prime tests to the base wheel, not simultaneous passage through every intermediate prime.

For p>10010 all endpoint offsets may be divided by 6 modulo p, and the resulting physical integer offsets are distinct in [0,10010]. Thus at any phase at most one offset can hit. The only phases forbidding every route are exactly the **144 mandatory offsets**. If a hit is optional, use any route avoiding that single endpoint. Put M=10010, let O be the common divided offset list in [0,M], and write a=p^(-1) mod M. Sort o∈O by k_o=a o mod M, taking k_M=M rather than zero. The bad macro-index residues in their correct order are exactly
```
r_o=(k_o p−o)/M .
```
The endpoints are r₀=0 and r_M=p−1. As the hub advances by M in divided units, the maximum number of allowable whole returns is the largest circular gap in this list minus one. In particular, uniformly over primes p>M,
```
max complete returns = (D(a)/M) p + O(1),
D(a) = max consecutive k-gap in the sorted marked list from 0 to M.
```
There are 2,880 unit classes. The exact extrema are **D_min=209** (a=1853 or 8157) and **D_max=932** (a=4481 or 5529). Thus the unavoidable offsets improve the former p−1 hub ceiling to at most **0.09311p+O(1)** complete returns. The formulas concern full hub-to-hub returns, with at most a bounded number of extra half-gaps before and after. For a single new prime each class's slope is attained in the phase model by choosing the longest clean interval; this does not construct prime runs. It also respects the [one-height mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md): a single fixed physical start is transported through all return factors.

## Replay

Take shortest from the symmetric-return note and add A,B,all:comps to its result, as in the common-hub census. Then run:
```js
const {A,all:components,W}=shortest(15,162,291,9,[7,11,13]);
const C=new Set(components.find(c=>c.length>1)),r=5092,x=u=>9+15*Math.floor(u/W),e=u=>Math.floor(u/W)%2;
const words=[];function go(u,S){for(const t of A[u])if(C.has(t)){if(t===r)words.push(S.slice());else go(t,[...S,t]);}}go(r,[r]);
const marks=words[0].filter(t=>words.every(w=>w.includes(t)));
const blocks=[];
for(let i=0;i<marks.length;i++){
 const choices=new Set;let base=0;
 for(const w of words){
  const l=w.indexOf(marks[i]),h=i+1<marks.length?w.indexOf(marks[i+1]):w.length;
  base=w.slice(0,l).reduce((n,u)=>n+4*x(u)+324,0);choices.add(w.slice(l,h).join(","));
 }
 blocks.push([...choices].map(q=>{let P=base;const O=[P];for(const n of q.split(",").map(Number)){
   O.push(P+2*(x(n)+162*e(n)));P+=4*x(n)+324;O.push(P);
 }return O;}));
}
if(words.length!==108||marks.length!==69||blocks.filter(B=>B.length>1).map(B=>B.length).join()!=="3,3,2,2,3")throw Error("factor");
const O=new Set(blocks.flat(2)), common=[],hist={};
for(const o of O){const absent=blocks.reduce((n,B)=>n*B.filter(a=>!a.includes(o)).length,1),w=108-absent;
 hist[w]=(hist[w]??0)+1;if(w===108)common.push(o/6);
}
if(JSON.stringify(hist)!=='{"36":33,"54":20,"72":24,"108":144}')throw Error("offset multiplicities");
const primes=[];for(let p=2;p<=61;p++)if(primes.every(q=>p%q))primes.push(p);
const first=[];
for(const p of primes.filter(p=>60060%p)){
 const f=Array.from({length:p},(_,r)=>blocks.reduce((n,B)=>n*B.filter(a=>a.every(o=>(r+o)%p)).length,1));
 const m=Math.max(...f.map((_,r)=>{let j=0;while(j<p&&f[(r+60060*j)%p])j++;return j;}));
 first.push([p,f.filter(Boolean).length,Math.max(...f),m]);
}
if(first.find(z=>z[3])?.join()!=="29,1,12,1"||first.find(z=>z[3]>1)?.[0]!==61)throw Error("small prime threshold");
const M=10010,g=(a,b)=>b?g(b,a%b):a,all=[];
for(let a=1;a<M;a++)if(g(a,M)===1){
 const B=common.map(o=>o===M?M:a*o%M).sort((x,y)=>x-y);
 all.push([Math.max(...B.slice(1).map((x,i)=>x-B[i])),a]);
}
if(all.length!==2880||all.filter(q=>q[0]===209).map(q=>q[1]).join()!=="1853,8157"||all.filter(q=>q[0]===932).map(q=>q[1]).join()!=="4481,5529"||all.some(q=>q[0]<209||q[0]>932))throw Error("extrema");
```
