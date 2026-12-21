# The 36-bit adaptive Gilbreath optimum needs modulus 7871

Combine [Weil's full-CRT 36-bit optimum](https://github.com/eliottcassidy2000/math/blob/a775b5ec4b3a9e8e6cb31aa1be71c0acff1905b1/research/weil-gilbreath-eleven-attempts-full-crt-36-bit-optimum.md) with the [37-bit sharp-cap point](https://github.com/eliottcassidy2000/math/blob/14c2f632f766a0cd3105661358e48075d6fa9f2e/research/lagrange-gilbreath-bit-cost-at-middle-modulus-frontiers.md). In the finite actual-transcript model, using only prime sites, one flagged whole-site erasure, at most 11 attempts, and charging the full attempted residue width, the smallest modulus ceiling compatible with **36 bits is 7871=17·463**. Thus the two objectives are genuinely different: 527 is the least possible ceiling at 11 attempts, and costs 37 bits.

The overlap must fit 20 bits because the eight isolated panels require 16 even on a branch with the erasure in the overlap. No one-site overlap certificate exists below 24769, so when looking for a ceiling of 7871 or less, there must be a clean pair after erasing the root. When the root succeeds it needs two distinct-site partners. An unnecessary noncertifying second read can be omitted: if it erases, the final read would still have to certify with the root. In this planted-transcript model we optimize on the actual residue answers.

Any used pair fits 18 bits, because the remaining required attempt costs at least two. Thus enumerate all certifying pairs at pair-width 18, with full gcd conflicts. For each root and each neighbouring site retain its least accepted modulus. Replacing a report there by this lesser modulus cannot increase bit width and preserves that same clean-pair edge. Choose two different neighbours whose combined width fits what remains after the root; minimize the larger modulus of the two. Independently, choose a fitting backup pair avoiding the root location, minimizing its larger modulus. The larger of these two requirements and the root's modulus is the cheapest ceiling for that root.

The enumeration gives 14,332 pairs after deleting redundant valuation-one factors of two. Exactly two roots attain 7871:

| First overlap report | Two possible partners if it succeeds | If first report is erased |
|---|---|---|
| 435679 mod 19 | 435733 mod 31 or 435763 mod 141 | 435763 mod 3 and 435733 mod 7871 |
| 435679 mod 31 | 435731 mod 47 or 435733 mod 221 | 435763 mod 3 and 435733 mod 7871 |

The first policy is the known attaining strategy and fits every global branch, including erasure at an isolated position. The second has widths 5+6 or 5+8 on its successful-first branch, and also fits the isolated-loss budget. Cofactor 463 also occurs as the [number of arc-count columns on 22 digraph vertices](https://github.com/eliottcassidy2000/math/blob/14ab1806f9a8ad62e9bddb70fab6b3e6b6d520e8/05-knowledge/results/a052283.out); that is a numerical echo, not a phase compatibility mechanism.

## Replay extension

Use exactly the `pairs(G,B)` function from Weil's pinned 36-bit note above. The following call raises its exhaustive pair-budget bound from 17 to 18 and replaces its final root scan.
```js
const {X,pairs,inspected}=pairs(G,18);
const w=m=>Math.ceil(Math.log2(m)), roots=new Map;
for(const [i,m,j,n] of pairs)
 for(const [s,a,t,b] of [[i,m,j,n],[j,n,i,m]]){
  const key=s+':'+a;
  if(!roots.has(key))roots.set(key,{s,a,L:new Map});
  const L=roots.get(key).L;
  L.set(t,Math.min(L.get(t)??Infinity,b));
 }
const E=pairs.slice().sort((a,b)=>Math.max(a[1],a[3])-Math.max(b[1],b[3]));
let cap=7871, win=[];
for(const {s,a,L} of roots.values()){
 if(a>cap)continue;
 const left=20-w(a), z=[...L];
 let t=Infinity;
 for(let j=0;j<z.length;j++)for(let k=0;k<j;k++)
  if(w(z[j][1])+w(z[k][1])<=left)t=Math.min(t,Math.max(z[j][1],z[k][1]));
 const e=E.find(u=>u[0]!==s&&u[2]!==s&&u[4]<=left);
 if(!e)continue;
 const v=Math.max(a,t,e[1],e[3]);
 if(v<cap){cap=v;win=[];}
 if(v===cap)win.push([X[s],a]);
}
win.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
if(inspected!==2383103||pairs.length!==14332||cap!==7871
 ||String(win)!=='435679,19,435679,31')throw Error('joint frontier');
```

This prices a finite residue observer, not consecutive-prime supply or the infinite Gilbreath leading wall.
