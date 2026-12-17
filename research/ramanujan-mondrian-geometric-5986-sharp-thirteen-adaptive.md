# Thirteen adaptive exact-side reads at full-area cap 5,986

The [bounded-area feedback census](https://github.com/eliottcassidy2000/math/blob/f3bc2fb9754b25d61514aa1abfa5af10f780418e/research/mondrian-geometric-feedback-erasure-and-one-error-banks.md) left **13–14** adaptive reads with one wrong tile report at cap 5,986. The sharp number is **13**. Cap means maximum absolute deviation of an individual tile's full area. Reports are exact pairs (width,height), not residues. All candidate layouts have the fixed contact fixture and box.

Use the [two cut graphs](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md), contracting widths of opposite-side height above 5,986 and heights of opposite-side width above 5,986, plus the boundary root identification. As that note proves, every allowed layout is constant across the contracted edges in the corresponding displacement coordinate, and every cut is realized by a unit shore move. Now apply the [axis-aware first-disagreement audit](https://github.com/eliottcassidy2000/math/blob/1807955e1e1600a726b97c5e8f381e1d58445d18/research/ramanujan-mondrian-24-high-residue-fixed-versus-adaptive.md): if tile t disagrees, the changed side identifies one axis in which any genuine rival separates the endpoints of t. The remaining matched queries must span both axes and must double-hit every bond containing t in the selected axis. Those tests are sufficient even if both reported sides change. For the all-agree path query the t column below. At the first disagreement, abandon the remaining main path and use the corresponding additional list. Reject on a second disagreement.

```
tile : width additions ; height additions
21: 6 9 10 11 14 15 16 17 19 20 24 ; 6 9 10 11 14 15 16 19 20
20: 6 9 10 11 14 15 16 19 23 24 ; 6 9 10 11 14 15 16 19
19: 6 9 10 11 14 15 16 23 ; 1 6 9 10 11 14 15 16
18: 6 8 10 11 12 14 15 ; 6 10 11 12 14 15 22
17: 6 9 11 13 15 16 22 23 ; 6 9 10 11 13 15
15: 6 9 10 11 13 16 23 ; 1 6 9 10 11 13
14: 6 9 10 11 13 ; 6 10 11 13 22
11: 6 8 9 10 ; 6 9 10 13
10: 6 9 12 ; 6 12
9: 6 8 12 ; 6
7: 6 8 ; 6
6: 8 ; none
```

All-agree paths must be double covers. The minimum size is 12, with 42 such banks. If a strategy ends at 12, consider its final tile: since 11 labels are not a double cover, a cut containing the final tile meets the bank in just two labels. At the last tile, return the signed unit displacement of the cut rival. The genuine fixture can use its lie there; the cut rival can use its lie at the other queried edge of that cut. Thus 12 reads cannot certify it. Unlike the 14-read strategy that always finishes a fixed double cover, the 13-read strategy often changes the bank at the first discrepancy.

## Replay adapter

Use the coordinate table and functions through `fast` in the [high-residue replay](https://github.com/eliottcassidy2000/math/blob/1807955e1e1600a726b97c5e8f381e1d58445d18/research/ramanujan-mondrian-24-high-residue-fixed-versus-adaptive.md), renaming its initial `xy` to `uncontracted`. Then run the following.

```js
function contract(G,L,opp,E){
 let map=new Map(G.flat().map(x=>[x,x===L?0:x]));
 const find=x=>map.get(x)===x?x:find(map.get(x));
 for(let i=0;i<G.length;i++)if(opp[i]>E){
  const a=find(G[i][0]),b=find(G[i][1]);map.set(Math.max(a,b),Math.min(a,b));
 }
 return G.map(([a,b])=>[find(a),find(b)]);
}
const V1=contract(V,16128,T.map(t=>t[4]),5986),H1=contract(H,13200,T.map(t=>t[3]),5986);
const axis=[minMasks(cutMasks(V1,16128)),minMasks(cutMasks(H1,13200))];
const xy=minMasks([...axis[0],...axis[1]]), R=fast(xy,2);
if(R.size!==12||R.count!==42)throw Error("double covers");
const mask=L=>L.reduce((a,i)=>a|(1<<(i-1)),0);
const O=[[21,[[6,9,10,11,14,15,16,17,19,20,24],[6,9,10,11,14,15,16,19,20]]],[20,[[6,9,10,11,14,15,16,19,23,24],[6,9,10,11,14,15,16,19]]],[19,[[6,9,10,11,14,15,16,23],[1,6,9,10,11,14,15,16]]],[18,[[6,8,10,11,12,14,15],[6,10,11,12,14,15,22]]],[17,[[6,9,11,13,15,16,22,23],[6,9,10,11,13,15]]],[15,[[6,9,10,11,13,16,23],[1,6,9,10,11,13]]],[14,[[6,9,10,11,13],[6,10,11,13,22]]],[11,[[6,8,9,10],[6,9,10,13]]],[10,[[6,9,12],[6,12]]],[9,[[6,8,12],[6]]],[7,[[6,8],[6]]],[6,[[8],[]]]];
let Q=0;
for(const [t,branches] of O){
 const b=mask([t]);
 for(let j=0;j<2;j++){
  const a=mask(branches[j]),G=Q|a;
  if((a&(Q|b))||pc(G)>12||xy.some(s=>!(s&G))||axis[j].some(s=>(s&b)&&pc(s&G)<2))throw Error("bad branch");
 }
 Q|=b;
}
if(pc(Q)!==12||xy.some(s=>pc(s&Q)<2))throw Error("bad bank");
```
