# All sixteen Petersen minor exits attain their one-center crossing minima on the same paid points

[The one-center census](https://github.com/eliottcassidy2000/math/blob/2fe7a91b888c4d996ead68365870d53a5d0005a0/research/riemann-harborth-one-center-integral-crossings-petersen.md) gave sharp restricted crossing counts 3,3,6 on K5, K3,3, and Petersen. We now keep *one* six-crossing drawing and inherit the archived [matching contraction and vertex-deletion suppression](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md). Contraction here means keep one named endpoint per pair and draw the abstract quotient on those representatives; suppression means replace each marked two-edge path by its straight chord. The distinction between straightening and retaining the path is essential.

**Result.** On every one of the 144 minimizing marked center orders, all ten vertex-deletion/suppression exits have exactly three crossing pairs on their remaining coordinates. Each of the six matching contractions admits a choice of its five representatives with exactly three crossing pairs; indeed between **8 and 16 of its 32** choices attain three. Thus all sixteen exits attain the restricted crossing lower bound on the same rational-distance point set, without moving a vertex. Since every pair on the named point set is paid, the new chords as well as the original edges have integer length after the same scaling. This is not the [unrestricted two-crossing shared-grid problem](https://github.com/eliottcassidy2000/math/blob/938d6e7f420afaf8b072d0ab77801532c83df73b/research/harborth-simultaneous-petersen-kuratowski-marked-integral-drawing.md), which uses a different placement method.

## Named exact witness

Use coordinates and outer/inner labels 0 through 9 from the one-center proof. For the six matchings, the choice counts and examples are:

```
0-1 2-3 4-9 5-7 6-8 : 16 : representatives 0,2,4,5,6
0-1 2-7 3-4 5-8 6-9 : 8 : representatives 0,2,3,5,6
0-4 1-2 3-8 5-7 6-9 : 12 : representatives 0,1,3,5,6
0-4 1-6 2-3 5-8 7-9 : 12 : representatives 0,6,2,5,7
0-5 1-2 3-4 6-8 7-9 : 16 : representatives 0,1,3,6,7
0-5 1-6 2-7 3-8 4-9 : 10 : representatives 0,6,2,3,4
```

On the ten K3,3 exits, each count is three, but whether those crossings are actually inherited is not constant. The ordered counts (two old edges, one new chord, two new chords), at deleted vertex 0 through 9, are:
```
0: 3,0,0
1: 0,0,3
2: 1,2,0
3: 1,1,1
4: 0,0,3
5: 0,0,3
6: 1,2,0
7: 1,1,1
8: 1,2,0
9: 1,1,1
```
In particular, deletion 0 inherits all three crossings; deletions 1, 4 and 5 inherit none and have three crossings solely between new chords. This is why an unlabelled crossing count misses how the [Kintali paid-rim](https://hexagonmath.org/pdf/2612.03660v1) information was transported.

## Exhaustion and representatives

The six matchings are the listed perfect matchings; a search pairing the first uncovered vertex with each remaining neighbor proves completeness. A five-vertex selection of representatives has three crossing pairs exactly when it includes the circle center and its other four points surround it. Otherwise it is convex and has five. To test the surround condition in the marked order, convert the four vertices to their positions in the doubled circular order of points and antipodes; their maximum cyclic gap must be strictly below half the circle. This avoids metric approximations. Across the 144 optimal marked orders, the sorted choice counts for the six K5 exits are:

```
8,10,12,12,16,16 : 24
10,10,12,12,16,16 : 12
8,10,12,16,16,16 : 24
10,10,12,16,16,16 : 36
10,10,10,16,16,16 : 8
10,12,12,16,16,16 : 24
8,12,12,16,16,16 : 12
12,12,12,16,16,16 : 4
```

For the K3,3 computation use the exact one-center census with the following small modification: when a new smaller minimum is found, clear an array of stored orders; at equality append `{p:p.slice(),ang,mask,b}`, just as for the original saved witness. Return this array as `opts`. Then append:
```js

const adj=(i,j)=>P.some(([a,b])=>a===i&&b===j||a===j&&b===i);
const vertices=Array.from({length:10},(_,j)=>j);
const exits=vertices.map(d=>{
 const V=vertices.filter(v=>v!==d&&!adj(v,d)), R=vertices.filter(v=>adj(v,d));
 return P.filter(([a,b])=>V.includes(a)&&V.includes(b)).concat(R.map(z=>V.filter(v=>adj(z,v))));});
function crossing(E,p,ang){
 let n=0;
 const mod=(x,N)=>(x+N)%N,bet=(a,b,c,N)=>mod(a-b,N)>0&&mod(a-b,N)<mod(c-b,N);
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){
 let [a,b]=E[i],[c,d]=E[j];if(new Set([a,b,c,d]).size!==4)continue;
 if(a&&b&&c&&d){if(bet(p[c],p[a],p[b],9)!==bet(p[d],p[a],p[b],9))n++;continue;}
 if(c===0||d===0){[a,c]=[c,a];[b,d]=[d,b];}
 const U=ang[p[a||b]], V=ang[p[c]],W=ang[p[d]];
 if(mod(W-V,18)<9?bet(U,V,W,18):bet(U,W,V,18))n++;
 }return n;
}

const a=allCenters(10,P), M=[[[0,1],[2,3],[4,9],[5,7],[6,8]],[[0,1],[2,7],[3,4],[5,8],[6,9]],[[0,4],[1,2],[3,8],[5,7],[6,9]],[[0,4],[1,6],[2,3],[5,8],[7,9]],[[0,5],[1,2],[3,4],[6,8],[7,9]],[[0,5],[1,6],[2,7],[3,8],[4,9]]];
const counts=new Map;
for(const g of a.opts){
 if(exits.some(e=>crossing(e,g.p,g.ang)!==3))throw Error("suppressed exit");
 const v=[];
 for(const U of M){
  let n=0;
  for(let k=0;k<32;k++){
   const S=U.map((a,i)=>a[k>>i&1]);
   if(!S.includes(0))continue;
   const p=S.filter(Boolean).map(i=>g.ang[g.p[i]]).sort((a,b)=>a-b);
   if(Math.max(...p.map((x,j)=>(p[(j+1)%4]-x+18)%18))<9)n++;
  }
  v.push(n);
 }
 const key=v.sort((a,b)=>a-b).join();
 counts.set(key,(counts.get(key)??0)+1);
}
if(a.opts.length!==144||
 JSON.stringify([...counts])!=='[["8,10,12,12,16,16",24],["10,10,12,12,16,16",12],["8,10,12,16,16,16",24],["10,10,12,16,16,16",36],["10,10,10,16,16,16",8],["10,12,12,16,16,16",24],["8,12,12,16,16,16",12],["12,12,12,16,16,16",4]]')throw Error("profile");
```
This is a result about a common marked placement under a specific circle restriction, not a verification of the full planar theorem or a Pollock bound.
