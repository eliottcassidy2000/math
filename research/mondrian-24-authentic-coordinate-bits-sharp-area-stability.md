# Sharp Mondrian stability with authentic coordinate bits

Fix the 24 labeled tiles, the directed contact incidences, and the 16,128 × 13,200 box. Areas below are always in the displayed **full** units, with nominal area 8,870,400 per tile. The [unrestricted positive-integer perturbation threshold](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md) is 3,465. Requiring authentic low digits of widths and half-heights changes it as follows. Write q=2^k.

| Authentic residues | q | Sharp minimum maximum area error of a distinct realization |
|---|---:|---:|
| Width and **full** height modulo q | 1 through 4,096, powers of 2 | 3,465q |
| Width and **half** height modulo q | 1 through 2,048, powers of 2 | 3,960q |
| Width and half height modulo q | 4,096 | 19,660,800 |
| Either convention | 8,192 or larger, powers of 2 | No distinct positive realization |

In particular, knowing the entire authentic parity placement in the half-height model increases geometric stability from 3,465 to **7,920**. Knowing the authentic two-bit word raises it to **15,840**. This differs from the [mod-4 certification problem](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md), where known parity does not change the minimal binding masks. We impose residue agreement on **side lengths**, not congruence to a target area. All bounds are attained by actual rectangular partitions where a distinct realization exists; no equal-area or pairwise-noncongruent condition is imposed on the perturbed pieces.

## Integer cuts at the two step sizes

Write Δw_i∈qZ and Δh_i∈kqZ with k=1 for full heights and k=2 for half heights (the published heights are even). By graph connectedness and the fixed boundary, these mean the same residues on all named potentials. The orthogonality ΣΔw_iΔh_i=0 follows by testing the height flow difference with the width potential difference. If the two changes have the same nonzero sign, the least absolute product change on that tile is at least

    q(h_i + k w_i − kq), if w_i>q and h_i>kq;
    q(h_i + k w_i + kq), otherwise.

For the first case compare decreasing both sides by one step, which costs less than increasing both. In the second case only increasing is possible. For the ranges asserted in the first two rows, the minimum of this bound over all tiles exceeds the displayed threshold. Thus any cheaper realization has no positive products Δw_iΔh_i; orthogonality then makes every product zero.

A change in only width at a tile costs at least qh_i, and a change in only height costs at least kqw_i. Contract edges with opposite-side length strictly above the respective allowed cutoff, merging the two boundary vertices in each axis. In the published data the first free component is at length 3,960 in the width graph (coordinates {5,376,7,168}) and 3,465 in the height graph (coordinate {7,890}). This gives the lower bound min(3960q,3465kq). For k=1 move the horizontal seam 7,890 down by q. For k=2 move both vertical seams 5,376 and 7,168 right by q. The replay checks every asserted step with exact areas, containment, and pairwise interior disjointness. Large seam shifts are checked geometrically, not presumed to preserve numeric ordering of disjoint maximal segments.

## The final dyadic step

For a residue step d in one axis, write each potential as its published value plus d times an integer. Along each directed edge of original length ≤d, the integer shift cannot decrease, because a decrease of at least one would make the side nonpositive. Thus directed reachability from the first terminal and to the last terminal force, respectively, nonnegative and nonpositive shifts.

At d=8,192 both graphs force all shifts zero by these short paths. At q=4,096 in the half-height model, height uses d=8,192 and is fixed; width uses d=4,096. Every width shift is nonnegative, and only four coordinates are not also forced nonpositive. The complete positive width enumeration consists of the reference and four nontrivial candidates. They shift a nonempty suffix of (2,048,3,456,5,040,6,888) right by 4,096 and leave everything else fixed. Their maximum area errors, from one shifted coordinate to four, are 19,660,800; 22,937,600; 25,804,800; 28,385,280. Every candidate also passes the geometric partition test. In particular the smallest comes from shifting just 6,888 to 10,984.


## Scope correction: named incidences versus the full adjacency list

The numbers in the table use fixed **side-to-coordinate incidences**, positivity, and rectangular partition. The attaining witnesses through q=2,048 in both conventions also preserve every pairwise tile adjacency. At q=4,096 full-side residues, the displayed 3,465q witness loses the named contact 14→12 and gains 11→18; it is not a realization of the stronger, fully marked adjacency diagram. [The stricter full-side result](https://github.com/eliottcassidy2000/math/blob/8eb22a8627f8520a480d04f16e6871eb0e5203bf/research/mondrian-24-sharp-congruence-stability-all-scales-and-free-boundary-veto.md) rules out any distinct realization at this step. At q=4,096 with half-height residues, **all four** nontrivial positive candidates lose the horizontal contact 13/16 and gain 8/17, including the cheapest 19,660,800 proposal. Thus there is no distinct fully adjacency-preserving realization at q=4,096 in the half-height convention either. This leaves the incidence-model counts unchanged.

## Exact replay

Coordinates are the [published certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), also recorded in the pinned [contact pairing check](https://github.com/eliottcassidy2000/math/blob/43ebc28c968331cbd4e843b322c5d3a111e504f6/research/mondrian-24-positive-rival-eleven-percent-area-defect.md).

```js

const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]],A=8870400;
const V=T.map(([,x,,w])=>[x,x+w]),H=T.map(([,,y,,h])=>[y,y+h]);
const w=T.map(z=>z[3]),h=T.map(z=>z[4]);
const nodes=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
function change(T,fx,fy){return T.map(([i,x,y,w,h])=>[i,fx(x),fy(y),fx(x+w)-fx(x),fy(y+h)-fy(y)]);}
function certify(S){
 if(S.some(([,x,y,w,h])=>w<=0||h<=0||x<0||y<0||x+w>16128||y+h>13200))throw Error("bounds");
 let sum=0;
 for(let i=0;i<S.length;i++){const [,x,y,w,h]=S[i];sum+=w*h;
  for(let j=0;j<i;j++){const [,u,v,W,H]=S[j];
   if(Math.min(x+w,u+W)>Math.max(x,u)&&Math.min(y+h,v+H)>Math.max(y,v))throw Error("overlap");
  }
 }
 if(sum!==24*A)throw Error("area sum");
 return Math.max(...S.map(z=>Math.abs(z[3]*z[4]-A)));
}
function lock(G,L,weights,c){
 const a=nodes(G),fixed=new Set([0,L]);for(const v of a)for(const [i,[u,t]] of G.entries())
   if(weights[i]>c&&(fixed.has(u)||fixed.has(t))){fixed.add(u);fixed.add(t);}
 return a.every(v=>fixed.has(v));
}
if(!lock(V,16128,h,3959)||!lock(H,13200,w,3464))throw Error("integer cut");
const id=x=>x;
for(const k of [1,2])for(let q=1;q<=(k===1?4096:2048);q*=2){
 const c=k===1?3465:3960;
 if(w.some((x,i)=>h[i]+k*x+((x>q&&h[i]>k*q)?-k*q:k*q)<=c))throw Error("same-sign bound");
 const S=k===1?change(T,id,y=>y===7890?y-q:y):change(T,x=>x===5376||x===7168?x+q:x,id);
 if(certify(S)!==q*c)throw Error("witness");
}
function cone(G,B,d){
 const a=nodes(G),lo=new Set([0]),hi=new Set([B]);
 for(const v of a)for(const [x,y] of G)if(v===x&&y-x<=d&&lo.has(x))lo.add(y);
 for(const v of [...a].reverse())for(const [x,y] of G)if(v===y&&y-x<=d&&hi.has(y))hi.add(x);
 return {lo:a.filter(x=>!lo.has(x)),hi:a.filter(x=>!hi.has(x))};
}
if([cone(V,16128,8192),cone(H,13200,8192)].flatMap(o=>[...o.lo,...o.hi]).length)throw Error("8192");
const t=cone(V,16128,4096);
if(t.lo.length||t.hi.join()!=="2048,3456,5040,6888")throw Error("4096");
let M=new Map,e=[];function scan(i){
 if(i<t.hi.length){const a=t.hi[i];for(let b=a;b<16128;b+=4096){M.set(a,b);scan(i+1);}return;}
 if(t.hi.every(x=>M.get(x)===x))return;
 const S=change(T,x=>M.get(x)??x,id);if(S.some(z=>z[3]<=0))return;
 e.push(certify(S));
}scan(0);
if(e.join()!=="19660800,22937600,25804800,28385280")throw Error("enumeration");

function contacts(T){
 const s=[];
 for(const [i,x,y,w,h] of T)for(const [j,a,b,W,H] of T)if(i!==j){
  if(x+w===a&&Math.min(y+h,b+H)>Math.max(y,b))s.push(i+">"+j);
  if(y+h===b&&Math.min(x+w,a+W)>Math.max(x,a))s.push(i+"^"+j);
 }
 return s;
}
const standard=contacts(T).join();
for(let q=1;q<=2048;q*=2){
 if(contacts(change(T,id,y=>y===7890?y-q:y)).join()!==standard)throw Error("height adjacency");
 if(contacts(change(T,x=>x===5376||x===7168?x+q:x,id)).join()!==standard)throw Error("width adjacency");
}
for(let j=0;j<4;j++){
 const set=t.hi.slice(j), c=contacts(change(T,x=>set.includes(x)?x+4096:x,id));
 if(c.includes("13^16")||!c.includes("8^17"))throw Error("strict-model exclusion");
}

```
