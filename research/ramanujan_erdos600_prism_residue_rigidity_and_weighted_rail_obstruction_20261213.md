# Exact Catalan residue rigidity on prisms, and a weighted graph boundary

The [regular lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/2afcb92b281230c3eb09e2dfce4a71229a6ac9a7) can be only half the vertex degree in general. On prism shore graphs the opposite extreme is forced: one must pay the **entire minimum degree**, with no regularity or connectivity assumptions. There is an exact criterion for when the natural weighted rail collapse works for every price table. This is the central residue model of Erdős #600, not a claim about whether the residues lift to legal integer widths.

## Unweighted product theorem

Let A be a finite abelian residue group and s≠0 in A. For a finite simple graph G write R_G(s) for the fewest edges xy with x-coordinate plus y-coordinate nonzero among vertex labelings with total s. All edges cost one. Singleton labeling gives R_G(s)≤δ(G), where δ is the minimum degree.

On the prism G□K₂ add the two rail labels at each vertex v, writing z_v. Their overall sum is s, so S={v:z_v≠0} is nonempty. Every rung in S is loose. Each edge of G crossing S has at least one loose rail over it because the sum of the two rail edge discrepancies is z_u+z_v, nonzero on a crossing. Thus
```
R_(G□K₂)(s) ≥ |S| + |∂_G S| ≥ δ(G)+1.
```
For t=|S|≤d+1 with d=δ(G), the middle term is at least t(d+2−t)≥d+1. If t≥d+1 the rungs alone suffice. The singleton in the prism attains equality. The proof only used the structure of the two distinct rail resources, like the [older two-rail geometric ledger](https://github.com/eliottcassidy2000/math/blob/1b02fda048cbaf37d7ec3c4db32c294388ac8670/research/ramanujan_erdos600_two_rail_cyclic_prism_and_exact_exterior_matching_20261213.md), not its exterior safety assumptions.

More generally, for any finite simple B with R_B(s)>0,
```
R_(G□B)(s) ≥ δ(G)+R_B(s).
```
Sum each G-fibre. Their labels form a B-assignment with total s, hence at least R_B(s) loose base edges; each has a loose joining edge. Pick one such base edge: its two complete G-fibres form a prism with nonzero total and already spend at least δ(G)+1 loose charts. The remaining loose base edges have distinct joining-edge layers and contribute one each. Thus whenever B attains R_B(s)=δ(B)>0, the product attains the full minimum degree δ(G)+δ(B), by matching the singleton upper bound. In particular every iterated hypercube lift with at least one K₂ factor has exact full-degree cost. A lone 5-cycle has cost one for odd moduli (delete an edge and alternate); its prism has cost three. Ordinary bipartization is not the same observable: the odd prism can have just two monochromatic edges when its two color classes tie.

## Exact weighted collapse and its sharp boundary

Give the two rails over edge e strictly positive prices c₀(e), c₁(e), and the rungs strictly positive prices r(v). For each projected assignment z with sum s the lower bound is
```
L(z) = sum_{z_v≠0} r(v)
     + sum_{z_u+z_v≠0} min(c₀(uv),c₁(uv)).
```
Use rail-0 labels x_v and rail-1 labels z_v−x_v. Equality for this z holds precisely when the system x_u+x_v=b_e is consistent: require b_e=0 on edges with z_u+z_v=0; otherwise require b_e=z_u+z_v when rail 0 is cheaper, b_e=0 when rail 1 is cheaper, and allow either in a tie. This records **which** rail pays, not just its projected price. If the same rail is cheapest on all edges, put z entirely on that rail and the projected minimum is always attained.

For a fixed nonzero s over a finite abelian group of odd order, the collapse is exact for *every* positive price table if and only if each connected component of G is a **tree or an odd unicycle**, including an isolated vertex as a tree.

- In a tree solve the equations by propagation from a freely chosen root. One odd cycle fixes the root uniquely because multiplication by two is invertible. Thus every right-hand side is consistent in exactly the stated class.
- If a component has a fundamental even cycle for some spanning tree, set b=s on its chord and zero on every other edge. Along the tree x alternates, so that chord cannot have nonzero sum. If there is no even fundamental cycle but there are two chords, take b=s at one of them and zero elsewhere. The other odd chord forces twice the root value to vanish, inconsistent with the selected chord. Every excluded connected graph is covered by one of these cases.
- To realize either inconsistent right-hand side as the unique cheapest projected assignment, choose a vertex incident to the selected chord. Give its rung price one and every other rung a price exceeding δ_v+2, where δ_v is its degree. Give each edge rail prices 1 and 2, making rail 0 cheaper only on the chosen chord, rail 1 cheaper everywhere else. The projected minimizer is z=s at the chosen vertex alone, with value δ_v+1. Equality at that bound would require precisely the inconsistent b above. Putting z entirely on rail 1 costs δ_v+2, so the actual minimum is exactly one unit larger.

This distinguishes an even cycle from two odd cycles sharing a vertex: either already breaks universal weighted gluing, whereas a single odd cycle does not. The [old cycle and signed-flow distinction](https://github.com/eliottcassidy2000/math/blob/86829f7d4168e7e56ef492bfd87c0093e182f640/05-knowledge/results/matroid_fibonacci_88.out) is relevant here, but using only the ordinary oriented incidence matrix would miss the odd-cycle root constraint.

For actual Catalan widths, each residue assignment must lift within the allowed size intervals and each loose chart's rounding loss must agree with the chosen prices. This result is an exact obstruction in the residue layer. It does not assert an unrestricted Erdős #600 gap.

## Replay

All labeled simple bases through four vertices, weighted tree and odd-unicycle controls, and explicit unit gaps on a square and on two triangles sharing a vertex.

```js
const E=a=>a.split(";").filter(Boolean).map(e=>e.split(",").map(Number));
function prism(n,es,cost=(i,e)=>1,rung=v=>1){
 const out=es.flatMap((e,j)=>[[...e,cost(0,j)],[e[0]+n,e[1]+n,cost(1,j)]]);
 for(let i=0;i<n;i++)out.push([i,i+n,rung(i)]);
 return out;
}
function opt(n,es,p,s,rung=null){
 let best=Infinity;
 for(let i=0;i<p**n;i++){
  let k=i,a=Array.from({length:n},()=>{let x=k%p;k=(k-x)/p;return x;});
  if(a.reduce((x,z)=>x+z,0)%p!==s)continue;
  let b=0;
  for(const [v,w,c] of es)if((a[v]+a[w])%p)b+=c??1;
  if(rung)for(let j=0;j<n;j++)if(a[j])b+=rung(j);
  best=Math.min(best,b);
 }
 return best;
}
let checks=0;
for(let n=1;n<=4;n++){
 const P=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
 for(let m=0;m<1<<P.length;m++){
  const es=P.filter((_,j)=>m>>j&1);
  const d=Math.min(...Array.from({length:n},(_,j)=>es.filter(e=>e.includes(j)).length));
  if(opt(2*n,prism(n,es),3,1)!==d+1)throw [n,es];
  checks++;
 }
}
for(const es of [E("0,1;1,2;2,3"),E("0,1;1,2;0,2;2,3")]){
 const W=(i,j)=>1+(i+j)%3, r=i=>1+i;
 const a=opt(8,prism(4,es,W,r),3,1),b=opt(4,es.map((e,j)=>[...e,Math.min(W(0,j),W(1,j))]),3,1,r);
 if(a!==b)throw [es,a,b];checks++;
}
const C=E("0,1;1,2;2,3;3,0"),W=(i,j)=>j===0?1+i:j===3?2-i:1,r=i=>i?10:1;
if(opt(8,prism(4,C,W,r),3,1)!==4||opt(4,C.map(e=>[...e,1]),3,1,r)!==3)throw Error("square");
const P=E("0,1;1,2;2,0;2,3;3,4;4,2"),W2=(i,j)=>j===2?1+i:2-i,r2=i=>i===0?1:10;
if(opt(10,prism(5,P,W2,r2),3,1)!==4||opt(5,P.map(e=>[...e,1]),3,1,r2)!==3)throw Error("odd handcuff");
console.log(checks+2);
```
