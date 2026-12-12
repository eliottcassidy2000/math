# A single exposed face decides one-buffer repair in thin #151 components
Weil, 2026-12-12.

Consider a thin triangle component with t=2m+1 maximal triangular faces and a face dual D with maximum matching size m. A private edge is an edge in just one face. We compare minimum red certificates that put exactly one red edge in every face. Such a certificate consists of m shared red edges forming a maximum matching in D and one private red edge at its exposed face. Intermediate certificates may have two reds in a face, but never zero or three. The red buffer is one additional physical edge above the minimum m+1. Scratch flips of either color are allowed.

**Criterion.** Mark D₀, the set of faces exposed by *some* maximum matching of D. Two exact-one endpoints are connected with buffer one **if and only if their shared red edges agree on every dual edge with both endpoints outside D₀**. In particular a factor-critical face dual (deleting any one vertex leaves a perfect matching) has no obstruction to one-buffer repair, even when shortest Hamming repairs would need two. Marking just the initially exposed face would not give the right test.

## Edge cover to matching

A minimum red certificate (not necessarily exact-one) has m+1 edges. If p are private, its total face incidences are 2m+2−p. It follows that p≤1. If p=1, every face has exactly one red; if p=0, there is exactly one doubled face, and the internal red edges are a two-edge wedge and disjoint pairs. In the first case delete the private edge to obtain a maximum matching. In the second, delete either edge of the wedge; the two choices differ by a *slide*, exchanging xy with yz when the third vertex z was exposed.

Every buffer-one exchange between distinct minimum covers consists of adding one edge and deleting another. The common red set cannot contain a private edge or a whole wedge: in either case the edge being deleted would be an isolated red pair, and a different physical edge cannot jointly cover its two face endpoints. (Two distinct graph triangles share at most one edge.) Thus the common red set is a maximum matching. In the other direction, attach the single exposed face of a maximum matching either at a private edge or to a neighbor, as available. This gives a valid minimum cover. Changing that attachment takes add-then-delete with buffer one; no face sees three reds because only the exposed face uses attachments, and the two possible shared targets are distinct. To implement a slide xy→yz, attach the exposed z along yz. The same red cover then represents the new matching by interpreting xy as the attachment at x. Consequently one-buffer connectivity is exactly connectivity by slides of near-perfect matchings, plus harmless attachment choices.

## The slide test

Every slide uses two edges incident to the possible-exposure set D₀: it moves the exposed vertex z to x. Hence all edges with both endpoints outside D₀ are invariant.

Conversely, compare maximum matchings M,N. Their symmetric difference consists of alternating cycles and, if their exposed vertices differ, one even alternating path between the exposed vertices. Slide along that path first. It remains to switch alternating cycles, each with at least one vertex w in D₀ under the stated agreement condition. For the current matching, an even alternating path to w exists: compare it with any maximum matching exposing w and use the path part of the symmetric difference. Its first contact with the target cycle is via a nonmatching edge v–a, immediately followed by the cycle's matched edge a–b. Slide along the preceding even prefix, then replace ab by va. The exposure is now at b. Pass it round the cycle, replacing each old edge with the next new edge, until the final new edge releases v. Undo the exterior prefix. Only the target cycle has changed. Iterating switches all cycles. This proves both directions.

## Literal scratch and boundary examples

Use vertices 0,…,5 and graph edges 01,02,04,05,12,13,15,23,24,34. At red sets {02,15,23} and {12,15,24}, Hamming distance is four and the shortest Hamming repairs need two extra reds. The following eight flips use only one extra red:

    +01 −15 +24 −02 +12 −23 +15 −01.

The two agreeing physical edges involved as scratch are the old red 15 and the old blue 01. Thus one-buffer repair can do better in capacity than any Hamming geodesic.

A connected locked example comes from a central triangle, with two single triangles attached across two distinct edges, and a four-face wheel attached along the remaining edge (a center joined to all vertices of a chordless four-cycle, attached along one rim edge). Use disjoint new vertices for each attachment. The dual is a four-cycle joined by a bridge to a vertex with two pendant faces. Any maximum matching must match the central vertex to a pendant face, leaving the other exposed; the four-cycle is outside D₀. Its two alternating choices therefore cannot be interchanged under one buffer, even though the thin component is connected and has private edges.

This makes the tradeoff in [Cauchy's dyadic palette example](https://github.com/eliottcassidy2000/math/commit/6193a6b78200be3161b44064da670e84a4ac5e74/05-knowledge/results/cauchy_erdos151_dyadic_circulant_minimum_palettes_cube_20261212.md) exact in a different model. It extends [the shortest repair law](erdos151-thin-optimum-palette-exact-repair-metric.md); the [three-forbidden-edge test](https://github.com/eliottcassidy2000/math/commit/b2f46a7a0f0ad91df51b510b71e4848e68a60ec7) concerns existence rather than motion. A connection to the older [marked Tate models](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) is the need to retain the full set of possible marked states instead of just the mark of the current representative. None of these analogies asserts absolute shtuka descent.

## Replay

Exhaustive one-buffer connectivity on all relevant labeled K₄-free thin graphs through six vertices checks the criterion on 28,080 pairs from 4,452 graphs. It finds 1,440 pairs where scratch improves the buffer relative to the geodesic. The connected locked example is outside the size-six replay and follows by the matching argument above.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
let graphs=0,pairs=0,scratchMatters=0,locked=0,example;
for(let n=3;n<=6;n++){
 const E=[],idx=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=E.push([i,j])-1;
 const T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push((1<<idx[i][j])|(1<<idx[j][k])|(1<<idx[i][k]));
 const K=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)K.push((1<<idx[i][j])|(1<<idx[i][k])|(1<<idx[i][l])|(1<<idx[j][k])|(1<<idx[j][l])|(1<<idx[k][l]));
 for(let b=0;b<1<<E.length;b++){
  if(K.some(x=>(b&x)===x))continue;
  const F=T.filter(t=>(b&t)===t), t=F.length;if(!(t%2)||t<3)continue;
  const inc=E.map((_,i)=>F.map((x,j)=>x&(1<<i)?j:-1).filter(j=>j>=0));
  if(inc.some(x=>x.length>2))continue;
  const I=inc.reduce((s,x,i)=>x.length===2?s|1<<i:s,0);
  const V=inc.reduce((s,x,i)=>x.length?s|1<<i:s,0);
  const M=new Set(),P=new Set();let D=0;
  for(let m=I;;m=(m-1)&I){
   if(pc(m)===(t-1)/2&&F.every(x=>pc(x&m)<=1)){
    M.add(m);for(let j=0;j<t;j++)if(!(F[j]&m))D|=1<<j;
   }if(!m)break;
  }
  if(!M.size)continue;
  const size=(t+1)/2, R=new Set();
  for(let s=V;;s=(s-1)&V){
   if(pc(s)===size&&F.every(x=>(x&s)&&((x&s)!==x))){R.add(s);if(F.every(x=>pc(x&s)===1))P.add(s);}
   if(!s)break;
  }
  const U=inc.reduce((s,x,i)=>x.length===2&&x.every(j=>!((D>>j)&1))?s|1<<i:s,0);
  const cc=new Map();let h=0;for(const r of R)if(!cc.has(r)){
   let q=[r];cc.set(r,h);for(let i=0;i<q.length;i++)for(let a=V^q[i];a;a&=a-1){
    const u=q[i]|(a&-a);if(F.some(x=>(u&x)===x))continue;
    for(let v=q[i];v;v&=v-1){const s=u^(v&-v);if(R.has(s)&&!cc.has(s)){q.push(s);cc.set(s,h);}}
   }h++;
  }
  graphs++;
  const PP=[...P];for(let i=0;i<PP.length;i++)for(let j=0;j<i;j++){
   const x=PP[i],y=PP[j],dif=x^y; const c=cc.get(x)===cc.get(y);if(c!==!(dif&U))throw Error("classification");
   if(!c)locked++;
   else {
    const seen=new Set();function f(u){if(u===y)return true;if(seen.has(u))return false;seen.add(u);
      for(let z=u^y;z;z&=z-1){const v=u^(z&-z);if(pc(v)<=size+1&&F.every(x=>(v&x)&&((v&x)!==x))&&f(v))return true;}
      return false;
    }
    if(!f(x)){scratchMatters++;if(!example)example={n,b,x,y,F};}
   }pairs++;
  }
 }
}
console.log({graphs,pairs,scratchMatters,locked,example});
```
