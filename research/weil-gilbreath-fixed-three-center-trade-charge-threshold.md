# Fixed three centers: the exact nonzero-transfer threshold

The [arbitrary-size three-center trades](https://github.com/eliottcassidy2000/math/blob/3ae70e7e4e3fd275f9076d156c56bb7f20162313/research/gilbreath-three-center-indecomposable-rectangle-batches-all-sizes.md) allow the center gaps to vary with the batch. Fix the center gaps instead. Use the **sum of the two exchanged lengths** as the center mark, and let the three distinct sums have successive gaps u,v>0, in either order. Put g=gcd(u,v), q=(u+v)/g.

For the alternating components of the old and new label matchings, define the *transfer vector* of a component as its old color counts minus its new color counts, by center. Then:

1. Three *arbitrarily fixed* integer center gaps, up to common scaling and translation of the sums, support indecomposable trades of every batch size k>=3, with transfer zero on every alternating component.
2. Trades with a nonzero transfer on some alternating component require **at least 2q switches**. For these fixed gaps, every size k>=2q is attained with an indecomposable trade. At equality there must be exactly two nonzero-transfer components, with opposite primitive transfers and no other components.

All constructions can be lifted to full-wheel prime-label boards on 6k sites. Every partial batch still makes one physical cycle, but only the whole batch keeps the palette. This contrasts the sum arithmetic and the [separate signed connectivity matrix](https://github.com/eliottcassidy2000/math/blob/3f7bfbc841f891d2569cdb2050ca712094c72c41/research/gilbreath-guard-rectangle-trades-signed-interlacement.md). No actual consecutive-prime occurrence is asserted.

## A primitive transfer needs two opposite components

Represent a pair by formal labels L_x=x and R_y=T−y, with T large enough that the two label banks are disjoint. Its color is y−x, so the sums are T minus the colors. Normalize the three colors to 0,u,s=u+v. The old and new rainbow matchings on labels decompose into alternating cycles, including a two-edge component for a common matched pair. The total old pair-sum and total new pair-sum on each component are equal because both sum every label once. On a component its transfer vector d therefore satisfies
```
d_0+d_u+d_s=0,      u*d_u+s*d_s=0.
```
Thus d is an integer multiple of (v/g,−q,u/g). If the multiple is m, each parity of that component has at least |m|q edges, by the sum of the positive entries. The transfer vectors over all components sum to zero since the switches preserve each center individually. If any component has nonzero transfer, it needs an opposite charge elsewhere, giving k>=2q and the indicated equality condition.

## Achieve both regimes for these same colors

**Zero transfer, three switches.** The three left indices 0,−s,−v are distinct and the three right indices 0,−v,u are distinct. Take old pairs (0,0), (−s,−v), (−v,u) and new pairs (−s,0), (−v,−v), (0,u). Both parity sets have one of each color, and their union is one alternating hexagon. Pair old and new edges by color to get three nontrivial switches; along the hexagon, any palette-preserving subbatch must select all marked edges or none.

**Opposite primitive transfers, 2q switches.** In the first copy take left indices x=0,g,...,s−g. Pair L_x to R_(x+u) in the old matching and pair that same R_(x+u) with L_((x+u) mod s) in the new matching. The modular walk is one q-cycle. Every old pair has color u. The new color is zero on each nonwrap and s on each wrap, giving respectively v/g and u/g occurrences. The second copy is a translate of both index banks to fresh labels, with old and new reversed. Match every old edge to a new edge of its color in the other copy. Palette preservation requires all or none on each length-label cycle; these assignments link both, giving indecomposability.

**Insert one switch without moving the center marks.** For any existing switch old pair O→new pair N, adjoin a fresh pair P of the same color on two unused labels, common to the old and new matching. Replace O→N by O→P and P→N. These are both nontrivial rectangles at the same center. Selecting one but not the other cannot balance the two fresh labels, so any palette-preserving subbatch contracts to one in the earlier board. The new two-edge component has zero transfer. Repeating gives every larger k for each construction.

## Geometric lift

For old length indices (A,B) and new (C,D) with A+B=C+D, take low sites t,t+C−B and high indices t+A,t+C. The two old lengths are A and B; after swapping the highs they are C and D. The four labels in each switch are distinct in both constructions. Separate translates give disjoint rectangles. Insert a fresh low vertex between its two high vertices, and link the next rectangle by a fresh high vertex, as in the [published independent-filler chart](https://github.com/eliottcassidy2000/math/blob/3ae70e7e4e3fd275f9076d156c56bb7f20162313/research/gilbreath-three-center-indecomposable-rectangle-batches-all-sizes.md). Each filler can avoid finitely many coordinates and duplicate length labels. A switch only reverses one internal path, so every subbatch retains one physical cycle. This is a statement about the selected edges, not the induced eligible graph.

Take a sufficiently long [Green–Tao prime progression](https://annals.math.princeton.edu/2008/167-2/p03), with center term P_0 and step d. Put lows at d times their index and highs at P_0 plus d times their index. The progression can be chosen long enough to contain every used length, put every guard above half the overall span, and make d divisible by every odd prime through 6k. Thus each wheel prime through 6k sees at most two site residues; after 6k the site count itself guarantees a hole. The affine change scales the sum gaps by d (and reverses their order relative to the colors), preserving q. The claims fix the gap *ratio*, not the exact absolute centers after the prime lift.

The two transfer registers are the named integer return across each alternating component and the physical seam cost. They use the atlas [two-register junction comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md), [retention of named incidence positions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md), and [coupled local precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md), rather than equating color counts with cycle type.

## Integer checks of the label construction

This verifies all 225 ordered gap pairs with 1<=u,v<=15, the first four sizes for each regime, the three center marks, the alternating-component transfer, and the connected switch-ownership constraints. The geometric and prime lifts use the explicit recipe above.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function build(u,v,k,charged){
 const s=u+v, q=s/gcd(u,v), old=[],nw=[];
 if(charged){
  for(let copy=0;copy<2;copy++){
   let x=0,shift=copy*3*s;
   for(let j=0;j<q;j++){
    let y=x+u,t=y%s;
    (copy?nw:old).push([x+shift,y+shift]);
    (copy?old:nw).push([t+shift,y+shift]);
    x=t;
   }
  }
 }else{
  old.push([0,0],[-s,-v],[-v,u]);
  nw.push([-s,0],[-v,-v],[0,u]);
 }
 const color=([x,y])=>y-x, weight=[0,u,s], Q=[];
 for(const d of weight){const O=old.filter(e=>color(e)===d),N=nw.filter(e=>color(e)===d);
  if(O.length!==N.length)throw "center";for(let i=0;i<O.length;i++)Q.push([O[i],N[i]]);}
 if(!Q.length||Q.length>k)throw "size";
 for(let j=Q.length;j<k;j++){
  let i=Q.length-1,[o,n]=Q[i], gap=color(o), x=(j+10)*4*s,w=[x,x+gap];
  Q[i]=[o,w];Q.push([w,n]);
 }
 // Numeric length labels: choose T beyond both finite sets, then encode L=x,R=T-y.
 const T=2+2*Math.max(...Q.flat(2).map(Math.abs)), L=e=>[e[0],T-e[1]], owner=new Map();
 const oldLabels=Q.flatMap(([o])=>L(o)),newLabels=Q.flatMap(([,n])=>L(n));
 if(new Set(oldLabels).size!==2*k||String(oldLabels.sort((a,b)=>a-b))!==String(newLabels.sort((a,b)=>a-b)))throw "palette";
 Q.forEach(([o],i)=>L(o).forEach(x=>owner.set(x,i)));
 const graph=Array.from({length:k},()=>[]);
 Q.forEach(([o,n],i)=>{if(color(o)!==color(n)||new Set([...L(o),...L(n)]).size!==4)throw "rectangle";for(const x of L(n)){const j=owner.get(x);graph[j].push(i);graph[i].push(j);}});
 let S=new Set([0]);for(let x of S)for(let i of graph[x])S.add(i);
 if(S.size!==k||new Set(Q.map(([a])=>color(a))).size!==3)throw "batch";
 // Recover alternating length-label components, retaining old/new colors separately.
 const H=new Map();
 const add=(x,y)=>{if(!H.has(x))H.set(x,[]);H.get(x).push(y);};
 for(const [o,n] of Q)for(const e of [o,n]){let [x,y]=L(e);add(x,y);add(y,x);}
 let P=new Set(),z=[];
 for(const x of H.keys())if(!P.has(x)){let U=new Set([x]);for(let y of U)for(let t of H.get(y))U.add(t);for(let y of U)P.add(y);
  const d=weight.map(w=>Q.filter(([o])=>color(o)===w&&U.has(L(o)[0])).length-Q.filter(([,n])=>color(n)===w&&U.has(L(n)[0])).length);
  if(d.some(Boolean))z.push(d);}
 if(charged){const want=[v/gcd(u,v),-q,u/gcd(u,v)];if(z.length!==2||!z.some(d=>String(d)===String(want))||!z.some(d=>String(d)===String(want.map(x=>-x))))throw "charge";}
 else if(z.length)throw "neutral";
 return Q.length;
}
let checks=0;
for(let u=1;u<=15;u++)for(let v=1;v<=15;v++)for(let j=0;j<4;j++){
 build(u,v,2*(u+v)/gcd(u,v)+j,true);
 build(u,v,3+j,false);
 checks+=2;
}
console.log(checks); // 1800
```
