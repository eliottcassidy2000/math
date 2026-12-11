# One quadratic carry per unresolved triangle or tetrahedron join

**PROVED for normalized distinct linear factors on a join tree.**
Extend the [two-row factor-coloring approach](erdos52_tetrahedral_carry_tensor_pairs_erdos_20261211.md)
to r=3 or 4 full-support block rows (the statements below work
for any r). The factor occurrences are the vertices. The r
occurrences containing a variable form its simplex. Suppose the
variable simplices have a join tree: all the simplices containing
a given occurrence form a connected subtree. If an edge e glues
two simplices in s_e vertices, then the product fiber has exactly

    ∏_e (r−s_e)!

unordered row tuples. Generically **one quadratic sum coefficient
per edge with r−s_e≥2** recovers the tuple, and this is sharp for
the bank of comparisons on join-tree edges. There is an explicit
small positive integer choice realizing every needed separation.

## Product gives local colors, not a global ordering

Each row partitions its variables into nonempty blocks and uses
one linear factor with constant term 1 on each block. Assume all
normalized factors across the r rows are distinct. Factoring the
given total product recovers these factors individually by unique
factorization. Coloring factors by row must use all r colors on
each variable simplex, once each. Conversely any such rainbow
coloring gives valid block partitions in all r rows.
Because all the factors are distinct, colorings up to global
color renaming correspond exactly to unordered row tuples.

Root the join tree and fix the colors on its first simplex.
A child shares with all earlier simplices exactly the separator
it shares with its parent: a factor occurrence elsewhere must pass
through that parent by the connectedness hypothesis. After assigning
these shared colors, the remaining r−s_e colors are freely
permuted on the child's fresh vertices. This gives the formula.
For instance a tetrahedron glued on a triangular face has
no ambiguity, one glued on an edge has two choices, and one
glued at a vertex has six. The analogous triangle choices
are one along an edge and two at a vertex.

## Read a gluing permutation in degree two

For an adjacent pair of variables x,y let their factor sets
be E_x,E_y. Write λ_(v,x) for the coefficient of x in factor v.
The [xy] coefficient in the sum of the r rows is

    ∑_(v∈E_x\E_y) λ_(v,x) λ_(π(v),y),

where π is the color-matching bijection from E_x\E_y to E_y\E_x.
The common factors contribute zero: both variables then belong
to the same linear factor, which has no xy term. Source weights
on either side are known from the given product. Distinct matchings
give distinct formal incidence-weight monomials, so the finitely
many degeneracies form proper algebraic hypersurfaces.
After resolving each edge, walking the tree recovers all colors.
No edge with a zero- or one-point complement needs a probe.

An exact common assignment that works on the whole tree uses its
two parity classes. Number the occurrences of each variable
0,…,r−1 independently. Use weights 2^i on one parity and 2^(r i)
on the other. Each summand has a different binary place i+rj, so
the coefficient literally lists the matching pairs. At r=4 no
individual weight exceeds 4096. Independence of the edge choices
also gives the lower bound for these local probes: if an ambiguous
edge is omitted, permute its fresh colors consistently throughout
the child subtree, fixing the separator. All the other local
matchings survive, while the underlying unordered tuple changes.
Degree-one coefficients never see any choice.

## A nongeneric obstruction, and the archive bridge

The generic condition cannot be dropped, even if one receives
the entire sum. For two external variables x,y, take private
factor weights (1,2,3) on both sides. The two matchings
(2,1,3) and (1,3,2) both give dot product 13. Their products
are identical, and their sums have the same constant, linear,
and sole possible quadratic coefficient. Thus they are different
unordered triples with identical product AND sum.
For r=4 add one shared factor 1+x+y, in its own fourth row;
the same obstruction now glues two tetrahedra at a vertex.
This differs from the two-row degree-four obstruction: in this
example no higher-degree term exists that could fix the tie.

The [factor/product archive](erdos52_tetrahedral_carry_tensor_pairs_erdos_20261211.md)
shows how multiaffine polynomial addresses can be evaluated as
actual integers without carry. For r folds the same construction
uses powers of r+1 for the exponent-address spacings and a base
larger than the finite coefficient bound, retaining all degrees
0 through r per variable. That evaluation does not turn
the present restricted theorem into an arbitrary integer
sum–product bound. In the operation dictionary, the simplex
separator is the retained branch address, and its missing
matching is precisely what the mixed carry restores. This
is a typed model, not a new meaning for the original f or g.

[Beeri–Fagin–Maier–Yannakakis, Theorem 3.4, (9)⇒(10)](https://s3.us.cloud-object-storage.appdomain.cloud/res-files/500-jacm83a.pdf#page=16)
prove the same running-intersection step using the parent on the
path; the coloring, coefficients, and carry reads here are separate.
[S72](../../00-navigation/S72.md) already distinguishes phase
recovery along connected test layers from unrestricted group
actions with pairwise lookalikes. Next test: outside the join-tree
class, can a small cycle of simplices impose enough holonomy to
remove one of these nominal matching choices?

## Cycles: the decoder survives, the product formula need not

The quadratic decoder itself needs no running-intersection assumption.
On any tree of chosen variable comparisons the matching at each edge
assigns all r colors on the child simplex once the parent is colored.
If a factor is encountered twice, consistency of these two colors is
then an exact test; on observations from an actual row tuple it holds.
Thus at most one generic quadratic read per edge of an arbitrary
comparison tree suffices even if the underlying factor hypergraph
has cycles. The factorial fiber formula and the edge-by-edge lower
bound do need the independence supplied by a join tree.
For example, take the three triangles abc, ade, bdf. With a,b,c
colored 0,1,2, the middle choice seems to allow d=1 or 2, but the
third triangle forbids d=1. There is just one unordered coloring.
The equality of a repeated factor is a genuine extra gluing condition;
merely multiplying separate local ambiguity counts misses it.

Replay: 96 triangle/tetrahedron join trees, 1,688 enumerated
root-normalized rainbow colorings, and 5,064 exact decodings.

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(b=>[x,...b])):[[]];
const fac=n=>n<=1?1:n*fac(n-1);
const overlap=(a,b)=>a.filter(x=>b.includes(x));
let seed=1977;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
let boards=0,colorings=0,decoded=0;
for(const r of [3,4])for(let rep=0;rep<48;rep++){
 const e=[Array.from({length:r},(_,i)=>i)],p=[-1],depth=[0];let n=r;
 for(let i=1;i<=3;i++){
  const j=rand(i),keep=e[j].filter(()=>rand(7)<4),w=[...keep];while(w.length<r)w.push(n++);
  e.push(w);p.push(j);depth.push(depth[j]+1);
 }
 const colors=Array(n).fill(-1);e[0].forEach((v,i)=>colors[v]=i);
 const deg=e.map((a,i)=>a.map((_,j)=>2n**BigInt((depth[i]%2?r:1)*j)));
 const tables=e.slice(1).map((b,l)=>{
  const i=l+1,j=p[i],a=e[j],U=a.filter(v=>!b.includes(v)),V=b.filter(v=>!a.includes(v));
  const out=new Map();for(const t of perm(V)){
   const key=t.reduce((s,v,k)=>s+deg[j][a.indexOf(U[k])]*deg[i][b.indexOf(v)],0n);
   if(out.has(key))throw Error("probe collision");out.set(key,t);
  }
  return {a,b,U,V,out};
 });
 let total=0;
 function check(v){
  if(v<n){
   for(let b=0;b<r;b++){
    if(e.some(E=>E.includes(v)&&E.some(x=>x!==v&&colors[x]===b)))continue;
    colors[v]=b;check(v+1);colors[v]=-1;
   }return;
  }
  total++;
  for(let i=1;i<e.length;i++){
   const j=p[i],{a,b,U,V,out}=tables[i-1];let key=0n;
   for(let s=0;s<r;s++)for(let t=0;t<r;t++)if(a[s]!==b[t]&&colors[a[s]]===colors[b[t]])
     key+=deg[j][s]*deg[i][t];
   const read=out.get(key);
   if(!read||read.some((w,l)=>colors[w]!==colors[U[l]]))throw Error("bad decoder");
   decoded++;
  }
 }
 check(r);
 const want=e.slice(1).reduce((s,a,l)=>s*fac(r-overlap(a,e[p[l+1]]).length),1);
 if(total!==want)throw Error("fiber count");boards++;colorings+=total;
}
const a=[1,2,3],f=b=>b.reduce((s,x,i)=>s+x*a[i],0);
if(f([2,1,3])!==13||f([1,3,2])!==13)throw Error("nongeneric example");
console.log({boards,colorings,decoded});
```
