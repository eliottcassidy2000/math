# One extra red in a balanced tripartite pocket has a unique defect edge

In the [degree-16 ternary red-budget problem](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md), every three-direction triangle relation gives complete tripartite patches K_(3,3,3) on affine planes. There is an exact local simplification for a near-minimum patch.

In K_(q,q,q), q≥3, a legal palette (each triangle has one or two reds) needs at least q² reds. There are **3·2^q−3** minimum palettes and **(6·2^q−3)q²** palettes with exactly one extra red. Every one-extra palette has its doubled triangles equal to the q triangles through **one edge**. That edge may itself be blue. If it is red, the palette is a minimum plus a single red flip; if blue, it determines the entire palette and the extra red cannot be removed by deleting any single red edge. There are exactly 3q² palettes of this latter type, 27 at q=3. This is a local form, not an increased lower bound on the unrestricted 81-vertex optimum.

## Minimum palettes

There are q³ triangles and every edge meets q of them, giving the bound. Equality means every triangle has exactly one red. Let A(x,y), B(x,z), C(y,z) be the three binary edge tables, with A+B+C=1 on every triple. For fixed z, A is one minus the sum of an x-function and a y-function, so it can vary with at most one of x,y (two nonconstant binary summands would produce a range of width two). If A is nonconstant and depends on x, subtraction across y forces C to depend only on z. Then C is identically zero, since any C(z)=1 would contradict A(x)=1 for some x. Thus B is the complementary function of x. The other cases follow by swapping parts, or all three tables are constant. The minimum palettes are three single complete part pairs, plus 2^q−2 nontrivial choices at each of three central parts. At each central vertex select which of the two other parts receives all its incident red edges.

## A one-extra support must be a line

Now D(x,y,z)=A+B+C−1 is a 0/1 array of weight q: it indicates doubled triangles. Every alternating mixed difference on a two-by-two-by-two box vanishes, since each edge table omits one variable. Fix a 1-entry (x₀,y₀,z₀). There are (q−1)^3 boxes containing it. Each needs another 1-entry. A different 1-entry can lie in at most (q−1)^2 such boxes, with equality only when it differs in exactly one coordinate (using q≥3). There are precisely q−1 other 1-entries, so all attain equality and their covered box families are disjoint. If two deviate in different coordinates, their box families intersect, impossible. Therefore all ones are on a single coordinate line. In triangle language they are all completions of one specific edge.

If that edge is red, removing it repairs precisely the q doubles. The defect edge is unique, so the (3·2^q−3)·2q² ways to take a minimum and add one blue edge are distinct. If the edge xy is blue, then all edges joining either marked endpoint to the third part must be red. Every other triangle has exactly one red. Plug in one marked endpoint at a time: between the two endpoint parts there can be no red incident to a marked endpoint, and there can be no red from either unmarked endpoint-part vertex to the third part. Thus every edge joining the two unmarked remainders must be red. Conversely this pattern is legal, with 2q+(q−1)²=q²+1 reds. It has no removable red, since the only edge contained exclusively in doubled triangles is xy, which is blue. The 3q² possible blue anchors give the other summand.

## Number bearings and the next global check

- The one-third budget **216** in the 81-vertex graph is unrelated to **216=6³** in the [decimal digit-cube archive](decimal_998001_cube_carry_graph_20261209/README.md), the leading coefficient for the 66…65 rail. In the smaller K_(2,2,2) we also find exactly **216** legal palettes with six reds. Here q=2 is a real hostile: a minimum-weight doubled-triangle support can use opposite cube corners rather than one line, so the q≥3 proof must not be read at q=2.
- The **72** phase slots and **25** reds also recall the [older 72-dimensional lattice note](../../01-canon/theorems/THM-487-the-72-frame.md), in which the symmetry group contains an SL₂(25) factor. Dimension and field size there are not slot and weight counts; this is just a numerical echo.
- In the 218-red search, whenever a relation plane contains only one pure excess, its entire mixed doubled set can now be encoded by one named anchor edge (red or blue). The direction of that anchor is the pure defect direction, since exactly one of the triangles through it is pure. Planes with two coincident excesses need a separate support analysis.

## Exact finite replay

Each choice of the first two pair tables determines which entries of the third table are forced or free by NAE. The replay counts all choices and the red sets that have no removable red.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
for(const q of [1,2,3]){
 const M=1<<(q*q),h=Array(3*q*q+1).fill(0),ir=Array(3*q*q+1).fill(0),examples=[];
 for(let A=0;A<M;A++)for(let B=0;B<M;B++){
  let forced=0,free=0,ok=true,F=0,U=0;
  for(let y=0;y<q&&ok;y++)for(let z=0;z<q;z++){
   let allow=3;
   for(let x=0;x<q;x++){
    const a=A>>(q*x+y)&1,b=B>>(q*x+z)&1;
    if(a===b)allow&=a?1:2;
   }
   if(!allow){ok=false;break;}
   if(allow===2){forced++;F|=1<<(q*y+z);}if(allow===3){free++;U|=1<<(q*y+z);}
  }
  if(!ok)continue;
  let c=1;const base=pc(A)+pc(B)+forced;
  for(let j=0;j<=free;j++){h[base+j]+=c;c=c*(free-j)/(j+1);} for(let z=U;;z=(z-1)&U){const C=F|z, red=base+pc(z);let hit=0;for(let x=0;x<q;x++)for(let y=0;y<q;y++)for(let t=0;t<q;t++){const a=q*x+y,b=q*x+t,c=q*y+t,f=(A>>a&1)|((B>>b&1)<<1)|((C>>c&1)<<2);if(f===1)hit|=1<<a;else if(f===2)hit|=1<<(q*q+b);else if(f===4)hit|=1<<(2*q*q+c);}if(pc(hit)===red){ir[red]++;if(red===q*q+1)examples.push([A,B,C]);}if(!z)break;}
 }
 if(h[q*q]!==3*2**q-3||h.slice(0,q*q).some(x=>x))throw Error(q);
 console.log({q,h:h.map((x,i)=>[i,x,ir[i]]).filter(x=>x[1]),first:examples[0],count:examples.length});
}
```
