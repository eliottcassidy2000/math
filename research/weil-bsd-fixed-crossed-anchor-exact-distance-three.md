# The exact distance-three repair of a fixed crossed-anchor bank

Fix three anchor roots and three anchor leaves and retain the [crossed-anchor bank](https://github.com/eliottcassidy2000/math/blob/33eb8ffad87058eaa2d90f79eef5ede20e7dfef9/research/weil-bsd-quaternion-crossed-anchor-exact-distance-two-snake.md). Write r=k−3, s=m−3 and N=rs for the hidden rook rectangle. If N>0, the exact number of extra mixed triangle reads needed for switching-class distance three is
```
ceil(3(N+1)/2).
```
If N=0 no extra read is needed. The result prices a **fixed base**, independently of the [reallocated global bank](https://github.com/eliottcassidy2000/math/blob/5cf1fe72f40ff3ff4e0ae32f6d065a9653b705ee/research/bsd-quaternion-all-mixed-distances-sharp-paired-extension.md). At 8 roots and 8 leaves the fixed-base optimum is 168+39=207, improving the [paired-row repair upper bound 221](https://github.com/eliottcassidy2000/math/blob/b2b84882ff250641b89da5ec3a788deeb492e516/research/erdos-bsd-mixed-bank-paired-repair-rounding.md). The global reallocation costs just 168 there.

The fixed-base cut criterion in the linked note says the extra reads must give a three-edge-connected graph on N hidden signs and the ground vertex. Non-ground edges must be rook moves. A ground edge is always available, with up to three distinct copies from different anchor marks. Thus degree at least three gives the lower bound. The constructions below achieve it, with every vertex cubic if N is odd and with only the ground of degree four if N is even.

## A cubic row construction

On any even cyclic set of at least four labels, take the two alternating perfect matchings of the cycle and the antipodal perfect matching. Their union is three-edge-connected: a cut with two cycle edges bounds one proper cyclic interval, so it is crossed by an antipodal edge; a cut with more cycle edges already has the required size. The union remains connected after removing any label, since the two alternating matchings contain the full cycle.

**An even dimension.** Transpose if needed to make the number of rows even. Suppose there are at least three columns. Put a horizontal cycle in every row. In the first three columns use the three matchings above on the row labels; in any remaining columns use any perfect matching. With just two rows use the single vertical matching in all columns instead. Every cell has degree three.

A cut splitting two rows costs at least four horizontal edges. If exactly one row is split, contracting the other row cycles leaves those rows connected by the vertical edges, since the graph on row labels stays connected after deleting the split row. If their sides differ this gives a vertical cut edge; if they all lie on the same side, at least one vertex of the split row has its vertical partner on the other side. The horizontal split adds at least two. If no row is split, use the three-edge-connected graph on the row labels (with at least three parallel edges in the two-row case). Now subdivide any two distinct edges and identify the new vertices as ground. A cut with ground outside and a proper nonempty subset of the old vertices inside never gets smaller: an old cut edge still contributes one, an old edge interior to the subset can contribute two instead of zero. The cut containing all old vertices has size four. The result has 3N/2+2 edges, as required.

**Both dimensions odd and at least three.** Again put horizontal cycles in the rows. Write s=2t+1. Choose the three special columns 0,t,2t. Use the three matchings on the r real row labels plus a ghost row in these columns. Replace the ghost endpoint in those three columns by one common ground vertex. In each other column, match the first r−1 real rows in pairs. In the last row match column j to column t+j for 1≤j<t. These are rook chords between the two intervals left over after removing the special columns.

All vertices, including ground, are cubic. A cut splitting at least two rows has at least four horizontal edges. With no split row the contracted special-column graph already gives three. If exactly one row is split, the special-column graph after deleting its row label still connects every other row to ground. If these have differing sides there is a cut edge in that graph, in addition to the two horizontal ones. Otherwise consider the cells of the split row on the opposite side. If their horizontal boundary has size greater than two there is nothing to prove. If it is exactly two they form one cyclic interval. In any row other than the last, every cell has an edge out of its row, so there is a third cut edge. In the last row an interval containing a special column also has an edge out. An interval avoiding all three special columns must sit in one of the two leftover strips, and a matching chord goes to the other strip, giving the third cut edge.

If both dimensions are two, use the square plus the wheel hub at ground. If one dimension is one, use the one-row construction of the fixed-base note: three parallel edges for a single hidden sign, a hidden pair with two ground edges per endpoint for two hidden signs, or the minimum size degree-three cycle-plus-antipodes construction on at least four vertices. Each has the stated size.

Every edge above maps to an available distinct triangle. A hidden rook move reads the triangle with both named cross signs. A ground edge uses an anchor on the applicable shore; for the single-column or single-row parallel cases use different anchors. The archive mechanisms are the rooted switching gauge, the [ghost-in-cycle design](https://github.com/eliottcassidy2000/math/blob/e17e947caf22d8321fad1cc4516333cdc81c7ee7/research/hadamard-bsd-mixed-bank-all-distances-wide-shores.md), and [the distance-two paired lift](https://github.com/eliottcassidy2000/math/blob/24f73e099c08c251f9272c36abd0f02aeb38f786/research/cauchy-bsd-quaternion-mixed-bank-exact-distance-two.md). The present graph is a finite observation model; the BSD same-family height step and prime-gap bounds are unaffected.

## Exact replay

For all 81 hidden rectangles up to 9×9, construct the repair graph, check rook incidence and edge count, and verify connectivity after every pair of edge deletions.

```js
function repair(r,s){
 if(r===0||s===0)return [];
 if(r===1&&s===1)return [[0,1],[0,1],[0,1]];
 if(r===1&&s===2)return [[1,2],[0,1],[0,1],[0,2],[0,2]];
 if(r===1&&s>=3){const E=[];const n=s+1,t=n>>1;for(let i=0;i<n;i++)E.push([i,(i+1)%n]);for(let i=0;i<t+(n%2);i++)E.push([i,i+t]);return E;}
 if(s===1)return repair(s,r).map(([a,b])=>[a,b]); // only one column: transposed numbering identical
 if(r===2&&s===2)return [[1,2],[2,4],[4,3],[3,1],[0,1],[0,2],[0,3],[0,4]];
 // If one dimension is even, make it the number of rows.
 if(r%2&&s%2===0 || s===2)return repair(s,r).map(e=>e.map(x=>x===0?0:1+((x-1)%r)*s+Math.floor((x-1)/r)));
 const E=[], pos=(i,j)=>1+i*s+j, add=(a,b)=>E.push([a,b]);
 const match=(v,t,f)=>{
  if(t===2){for(let j=0;j<v/2;j++)f(j,j+v/2);}
  else for(let j=t;j<v+t;j+=2)f(j%v,(j+1)%v);
 };
 for(let i=0;i<r;i++)for(let j=0;j<s;j++)add(pos(i,j),pos(i,(j+1)%s));
 if(r%2===0){
  if(r===2){for(let j=0;j<s;j++)add(pos(0,j),pos(1,j));}
  else for(let j=0;j<s;j++)match(r,Math.min(j,2),(a,b)=>add(pos(a,j),pos(b,j)));
  const edges=E.splice(0,2);for(const [a,b] of edges){add(0,a);add(0,b);}
 }else{
  const t=(s-1)/2, specials=[0,t,2*t];
  for(let j=0;j<s;j++){
   const h=specials.indexOf(j);
   if(h>=0)match(r+1,h,(a,b)=>add(a===r?0:pos(a,j),b===r?0:pos(b,j)));
   else match(r-1,0,(a,b)=>add(pos(a,j),pos(b,j)));
  }
  for(let j=1;j<t;j++)add(pos(r-1,j),pos(r-1,t+j));
 }
 return E;
}
function test(r,s){
 const N=r*s,E=repair(r,s),n=E.length;
 const chk=(v,msg)=>{if(!v)throw Error([r,s,msg]);};
 chk(n===Math.ceil(3*(N+1)/2),"count");
 const mult=new Map;
 for(const [a,b] of E){
  chk(a!==b,"loop");
  if(a&&b)chk(Math.floor((a-1)/s)===Math.floor((b-1)/s)||(a-b)%s===0,"rook");
  const key=[Math.min(a,b),Math.max(a,b)].join(",");
  mult.set(key,(mult.get(key)||0)+1);chk(mult.get(key)<=(a&&b?1:3),"multiplicity");
 }
 const J=Array.from({length:N+1},()=>[]);
 E.forEach(([a,b],i)=>{J[a].push([b,i]);J[b].push([a,i]);});
 for(let i=0;i<n;i++)for(let j=0;j<i;j++){
  const D=[0],seen=new Set(D);
  for(let k=0;k<D.length;k++)for(const [v,e] of J[D[k]])if(e!==i&&e!==j&&!seen.has(v)){seen.add(v);D.push(v);}
  chk(D.length===N+1,"two erasures");
 }
}
for(let r=1;r<=9;r++)for(let s=1;s<=9;s++)if(r*s>=1)test(r,s);
```
