# Every folded CRT collision below twice the box rank

The [box and first hexagon theorem](https://github.com/eliottcassidy2000/math/blob/a8ab009d78a89ce58807b1c0aecdda1967acb659/research/folded-smith-crt-first-nonbox-hexagon.md) starts with a signed integral tensor of zero sums on every coordinate line. It represents two multisets that agree on each one-axis-drop packet, after canceling common exponents. Width is strictly less than one full CRT period. Write r=2^(d−1) for the minimum positive mass of a nonzero d-axis tensor. We classify **all effective ranks less than 2r**, not just the first two ranks.

## Subdoubling classification

At rank r the tensors are the unit alternating binary boxes. Every other tensor below 2r has a three-label axis whose slices, in some order, are X, Y, and −X−Y. X and Y are unit alternating binary boxes. They have identical pairs on all but k of the remaining axes; on exactly k axes the two pairs share one label. Their signs are opposite wherever they overlap. The complete list of possible effective ranks is
```
r, and 2r − r/2^k   for 1 ≤ k ≤ (# axes of size at least 3) − 1.
```
In particular the 7r/4 class is exactly the two-overlap-axis shape, and the next possible mass is 15r/8, requiring four nonbinary axes.

**Proof.** If no axis uses three labels, the line equations force one integer coefficient on a binary checkerboard; only its unit coefficient fits below 2r. Otherwise slice on an axis using at least three labels. Four occupied slices would already cost 2r. At most one of the three slices can be nonminimal: the first-gap theorem in one lower dimension charges at least 3r/4 per nonminimal slice and r/2 for a minimum one, so two nonminimal slices would charge 2r. In dimension two use the immediate one-axis bound (every nonminimum zero-sum vector has positive mass at least two); dimension one has only the box below twice the minimum. The two minimal slices are X and Y. The third is forced by the line sums along the slicing axis.

The intersection of two Cartesian boxes is the product of the intersections of their pairs. If that intersection is empty or if signs agree there, the third slice has mass r and the total is 2r. The relative sign is constant on the intersection: where both labels survive, both factors alternate, and a singleton contributes a fixed sign. Thus some positive fraction must cancel. Identical supports with opposite sign would make a zero third slice. In all other cases admitting cancellation, exactly k≥1 factors have a singleton intersection and the overlap cardinality is r/2^k. Canceling it reduces the total positive mass by that cardinality, giving the formula. Conversely, choose the k axes, a common label and two alternatives on each, and the opposite relative sign on the overlap. The construction has the claimed mass and zero line sums. This argument requires no field structure on the axes.

## Exact width changes

For CRT axes, translate the shared labels on the k differing axes to zero, put one binary label at zero on every remaining axis, and put the label of X at zero on the slicing axis. Enumerate ordered nonzero alternatives in the ternary coordinates and each nonzero gap for the binary pairs. All such coordinate translations are one cyclic CRT translation. Cut the resulting support at its largest circular gap to obtain its minimum physical width. These are exact widths of the **new** shape, not cumulative minimum widths at ambient rank.

| Axes | First width at shape 7r/4 | First width at shape 15r/8 |
|---|---:|---:|
| (2,3,5,7) | 172 | impossible |
| (2,3,5,11) | 266 | impossible |
| (3,4,5) | 36 | impossible |
| (3,5,7) | 67 | impossible |
| (3,4,5,7) | 312 | 336 |

So (2,3,5,7) stays at width **169** for ambient ranks 12 through 15: the third shape appears at rank 14 but is wider. Likewise (2,3,5,11) stays at 257. On (3,4,5), the rank-seven shape strictly improves width 42 to **36**. For (3,4,5,7), the box and hexagon widths are 323 and 329 (the earlier box/hexagon replay on this input), so the rank-fourteen shape improves the cumulative width to **312**, which rank fifteen does not improve.

The [signed edge-orbit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/signed-edge-orbit-defect/archive-notes.md) motivates retaining the relative sign on a common fiber. The [proper-coset coverage translation](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/elementary-abelian-minimal-proper-coset-cover.md) is another comparison where forgetting which labels overlap makes an otherwise sharp count too weak. The [whole-packet distance theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/943b1f51ca171c22e41819b900fa64a31563f316/sources/folded-smith-packet-distance-by-coordinate-coverage.md) treats a full period; the width table is strictly a finite-width refinement. No identification with the original Project 11 quotient or with arithmetic prime data is asserted.

## Replay

```js
function S(n,k){
 const a=[];function go(i,L){if(L.length===k){a.push(L);return}
  for(let j=i;j<n;j++)go(j+1,[...L,j]);}
 go(0,[]);return a;
}
function scan(a,k){
 const P=a.reduce((s,p)=>s*p),K=a.map(p=>P/p),d=a.length;
 let best=P,hits=0,wit=null;
 const list=(n,m)=>m===1?Array.from({length:n-1},(_,i)=>[0,i+1]):
  Array.from({length:n-1},(_,i)=>i+1).flatMap(i=>Array.from({length:n-1},(_,j)=>j+1).filter(j=>i!==j).map(j=>[0,i,j]));
 const visit=(lists,f,i=0,C=[])=>{if(i===lists.length){f(C);return}for(const l of lists[i])visit(lists,f,i+1,[...C,l]);};
 for(let s=0;s<d;s++)if(a[s]>=3)for(const J of S(d,k))
 if(!J.includes(s)&&J.every(j=>a[j]>=3)){
  visit(a.map((v,i)=>list(v,i===s||J.includes(i)?2:1)),L=>{
   const D=new Map();
   function add(e,z){e%=P;D.set(e,(D.get(e)??0)+z)}
   const root=L[s].map(t=>t*K[s]);
   for(const b of [0,1]){
    const lists=L.map((x,i)=>i===s?[0]:J.includes(i)?[x[0],x[b+1]]:x);
    visit(lists,v=>{
      const e=v.reduce((n,x,i)=>n+x*K[i],0);
      const z=((v.filter(x=>x!==0).length+b)&1)?-1:1;
      add(e+root[b],z);add(e+root[2],-z);
    });
   }
   const support=[...D].filter(([,z])=>z).map(([e])=>e).sort((a,b)=>a-b);
   if(support.length!==2**(d+1)-2**(d-k))throw Error("bad support");
   const gaps=support.map((x,i)=>i===0?P+x-support.at(-1):x-support[i-1]),g=Math.max(...gaps);
   hits++;
   if(P-g<best){best=P-g;const left=support[gaps.indexOf(g)];wit=[...D].filter(([,z])=>z).map(([e,z])=>[(e-left+P)%P,z]);}
  });
 }
 if(wit)for(const q of K){
  const v=new Int16Array(q);for(const [x,z] of wit)v[x%q]+=z;
  if(v.some(Boolean))throw Error("fold mismatch");
 }
 return [best,hits];
}
const out=[[2,3,5,7],[2,3,5,11],[3,4,5],[3,5,7],[3,4,5,7]].map(a=>scan(a,2));
out.push(scan([3,4,5,7],3));
if(String(out)!=="172,2160,266,6480,36,432,67,2160,312,26352,336,17280")throw Error(String(out));
```
