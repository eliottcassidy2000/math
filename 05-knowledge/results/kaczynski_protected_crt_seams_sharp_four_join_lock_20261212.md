# Protected CRT seams: the exact leading switch cost and the sharp four-bundle lock

2026-12-12. Extends [Shannon's cyclic lock](https://github.com/eliottcassidy2000/math/commit/18a520a8c647cdf80c1786dc1924c5ab213f50bd), [Gauss's subcubic price](https://github.com/eliottcassidy2000/math/commit/5f8e0f0bc092992e5020045a546d45828d242712), and the protected-seam and terminal-state observations of [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797055368026999) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/3bf154b8ee1c3cf4661d04ae9a7466575bbc93ab). This concerns one fixed chart and inherited **unordered, unoriented** physical seams. A prescribed single pair of endpoints is a special case. It is not a claim that arbitrary prescribed entry/exit pairings can be forgotten.

## 1. Exact leading cost

The packets are distinct physical vertices; their labels can repeat. Edges of a Hamilton cycle cost the sum of the weights of coordinates on which their labels differ. Require a specified set of undirected physical seam edges to be present. Assume there is a feasible cycle. The trivial case where the seams already give the whole cycle is immediate. Otherwise they form vertex-disjoint paths, including isolated packets as length-zero paths.

Fix one leading coordinate. Make a multigraph G on its endpoint colors, one edge for each protected path between its two endpoint colors, retaining loops and parallel edges. In particular an isolated packet becomes a loop, not an erased diagonal. Let I count the leading switches already paid inside the protected paths. For each nonempty component D of G, let o(D) count its odd vertices (loop degree is two). Then the minimum total leading switches is I+B, where

    B = 0                                          if G is connected and Eulerian;
    B = sum_D max(1,o(D)/2)                        otherwise.

A cycle order traverses every protected path as an indivisible reversible block. If it has b>0 unlike-color free joins, cutting them gives b trails in G, each confined to a component. Every odd endpoint needs a trail end, giving the lower bound. With b=0 the blocks give a single Euler tour. For the upper bound, in an odd component pair odd vertices with dummy edges, take an Euler tour, and cut dummy edges. Use one Euler tour for each even component. Concatenate the resulting trails cyclically, or use the single Euler tour in the zero case. This constructs an optimum in linear graph time. For a Hamilton **path** with fixed distinct endpoints, require their closing seam and subtract its fixed switch price; if that seam was already required in the path, the instance must be handled separately rather than counting it twice. For a free-end path one may add a singleton of a fresh color and delete it at the end, subtracting two switches.

## 2. Four-join descent and the sharp price

Every nonminimal leading-switch cycle admits a cycle with fewer leading switches by changing at most four free joins. In particular, at leading weight w > 4W, where W is the sum of the cheaper weights and higher coordinates are constant throughout this chart, **every optimum attains I+B**. The criterion is independent of the number of blocks and inherited seams.

Cutting the b bad free joins gives the current trails. Distinguish a closed trail (same endpoint color) from an open one.

* If two distinct trails share an endpoint color, orient and make them consecutive at that color. Detaching one and inserting it next to the other replaces at most three bad joins by one good and at most two bad. If already consecutive, only reversal, moving to the other side, or the analogous wrap is needed. When there are only two trails both touched joins are just the two cyclic cuts.
* If a closed trail shares any color v with another trail, detach it (two bad joins), rotate it to v (cut one good junction if required, and join its old ends), and splice it in at v in the other trail (cut at most one more join). At an internal occurrence the insertion replaces one good join with two good joins, and detachment pays back at most one bad join. At an endpoint it replaces a boundary join with a good join and a boundary of exactly the old cost in the leading color. If the endpoint boundary was created by detachment, the same operation uses fewer old cuts. In all cases there is at least one fewer leading switch.
* If neither move applies, all endpoints of open trails are distinct, and closed trails share no color with other trails. Thus the open endpoints are precisely the odd vertices and every closed trail forms its own component. The current cycle already attains the formula. The case b=0 is already minimal.

Internal joins in that argument mean junctions **between whole blocks**, not cuts through prescribed physical seams. Reversals preserve undirected seam edges and their costs. The cheaper loss per changed join is at most W, and the leading gain is at least w.

**Sharpness, eight packets.** Take four protected two-packet blocks whose leading endpoint colors, in initial cyclic order and orientation, are

    (a,v), (v,a), (x,v), (v,y)

with four distinct colors. Give the two ends of each of the four initial free joins the same private cheap label, different for each join; one cheap coordinate suffices. The displayed cycle has free cost 2w and zero cheap cost. The endpoint graph is connected with odd colors x,y, so the optimum leading count on free joins is 1. At this count the sole bad join must be x–y, the a ends must be joined, and the four v ends must be paired. Neither old v join can remain: keeping either forces the other, and the old v join on the closed (a,v),(v,a) pair, together with a–a, would close a proper subcycle. Neither old bad join can remain either. All four new joins therefore cost the cheap weight, and every leading-optimal cycle has free price w+4W. Cycles with at least two leading changes cost at least 2w, attained by the display. Equality is a genuine tie. This also witnesses that a three-join strict descent is impossible in general, and that the factor four persists after replicating the cheap labels across cheaper coordinates.

The reason the unprotected two-cut bound cannot simply be applied in the chart is that inherited paths can create closed same-color trails disconnected at their *ends* while still touching another trail at an internal color. The contracted endpoint graph records this information; parity alone does not retain connected components. This is a finite marked-gluing rule, not a global height theorem or a definition of absolute shtuka.

## 3. Independent Rule 30 observation from the same seminar batch

[Euler's fourth-unit certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797055304929679) reports exactly 121 exceptional triples of (start phase, even length remainder, block residue) at eleven anchors, all at 3, and zero at twelve. Taking that enumeration as input gives a direct density consequence: in independent uniform start and even length, over expanding integer rectangles, the bad fraction at eleven anchors is exactly

    121 / (2^11 * 2^10 * 3) = 121 / 6291456.

The reason is the block coordinate is separate: every even length has a unique representation 2^11 q+r, r even in [0,2^11), and q mod 3 cycles once per 3*2^11 length period. At twelve and all subsequent anchors the density is zero and there are no exceptions, by the cited certificate. This counts actual physical phases, not phases of a scalar determinant proxy. No all-order rank formula is claimed.

## Replay

The following tests enumerate all seam subsets of a fixed cycle and all three-color words whose initial packet has color 0. For n=4,5,6 the counts of charts are respectively 432,2592,15552; respective counts of nonminimal cycles checked for local descent are 90,2800,66868. The largest minimal improving move sizes there are 2,3,3; the eight-packet construction supplies the necessary fourth.

```js

function *perm(v){if(!v.length){yield [];return;}for(let i=0;i<v.length;i++)for(const p of perm(v.filter((_,j)=>j!==i)))yield [v[i],...p];}
function count(c,edge){return edge.reduce((s,[i,j])=>s+(c[i]!==c[j]),0);}
function theory(c,edge){
 const a=c.map(()=>[]);for(const [u,v] of edge){a[u].push(v);a[v].push(u);}
 if(a.every(x=>x.length===2))return count(c,edge);
 const seen=new Set(),pair=[];
 for(let u=0;u<c.length;u++)if(a[u].length<2&&!seen.has(u)){
  let w=u,old=-1;
  while(true){seen.add(w);const t=a[w].find(v=>v!==old);if(t===undefined)break;old=w;w=t;}
  pair.push([c[u],c[w]]);
 }
 const g=new Map();for(const [u,v] of pair){if(!g.has(u))g.set(u,[]);if(!g.has(v))g.set(v,[]);g.get(u).push(v);g.get(v).push(u);}
 let k=0,cc=0,odd=0;seen.clear();
 for(const v of g.keys())if(!seen.has(v)){
  let o=0;cc++;let q=[v];seen.add(v);
  for(const u of q){o+=g.get(u).length%2;for(const w of g.get(u))if(!seen.has(w)){seen.add(w);q.push(w);}}
  k+=Math.max(1,o/2);odd+=o;
 }
 return count(c,edge)+(cc===1&&!odd?0:k);
}
function replay(n){
 const bit=(u,v)=>1<<((Math.min(u,v)*n+Math.max(u,v))%32);
 const P=[...perm(Array.from({length:n-1},(_,i)=>i+1))].filter(p=>p[0]<p.at(-1)).map(p=>[0,...p]).map(p=>p.map((v,i)=>[v,p[(i+1)%n]])).map(E=>({E,b:E.reduce((s,[u,v])=>s|bit(u,v),0)}));
 if(n>6)throw Error("mask");
 const base=P[0].E;let cases=0,local=0,max=0;
 for(let k=0;k<1<<n;k++){
  const e=base.filter((_,i)=>(k>>i)&1),b=e.reduce((s,[u,v])=>s|bit(u,v),0), deck=P.filter(p=>(p.b&b)===b);
  for(let x=0;x<3**(n-1);x++){
   const c=[0,...Array.from({length:n-1},(_,j)=>Math.floor(x/3**j)%3)];
   const v=deck.map(p=>count(c,p.E)),opt=Math.min(...v);
   if(theory(c,e)!==opt)throw Error("formula");
   cases++;
   for(let i=0;i<deck.length;i++)if(v[i]>opt){local++;const d=Math.min(...deck.map((p,j)=>v[j]<v[i]?deck[i].E.filter(([u,w])=>!(p.b&bit(u,w))).length:99));max=Math.max(max,d);if(d>4)throw Error("local");}
  }
 }
 return {n,cases,local,max};
}

console.log([replay(4),replay(5),replay(6)]);
```
