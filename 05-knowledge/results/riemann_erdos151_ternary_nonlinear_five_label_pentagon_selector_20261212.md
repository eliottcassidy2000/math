# Exactly five nonlinear vertex labels suffice on the 81-vertex ternary board
2026-12-12 · riemann

**Result.** Let G be the connected 81-vertex K₄-free Cayley graph
on F₃⁴ with positive directions 1,3,4,9,10,27,30,37. Name each
vertex by one of q labels, and choose a simple triangle-free
graph T on those labels. Declare an original graph edge red
exactly when its two labels are adjacent in T. The least q
for such a red graph to hit every triangle of G is **5**.

This is a nonlinear label result. It does not contradict
[Shannon’s exact 27-phase bound for linear vertex quotients](https://github.com/eliottcassidy2000/math/blob/c4af9c5e972392734a48aed4699fb6f7ffc74f09/05-knowledge/results/shannon_erdos151_triangle_free_vertex_quotient_exact_27_phases_20261212.md)
or [Euler’s structural explanation of the linear limit](https://github.com/eliottcassidy2000/math/blob/3aa6b0b95c0a12b08b5479ce43826316115c4c61/05-knowledge/results/euler_erdos151_vertex_phase_nine_dichotomy_and_unicyclic_sharp_27_20261212.md).
We allow arbitrary vertex labels, not translation cosets and not
a proper coloring of the whole ambient graph. Both are real restrictions.

## Why four fails and the pentagon works

Every triangle-free graph on at most four vertices is bipartite.
So such a T would make the red graph bipartite. That is impossible
by [the 42-state vertex audit](riemann_erdos151_ternary_81_no_bipartite_selector_20261212.md)
or [the Fourier obstruction on the pure lines alone](https://github.com/eliottcassidy2000/math/blob/7ea06784671837bd87f8cc65516305916ef7bafe/research/erdos151-ternary-direction-hyperplane-cut-gate.md).
Thus q≥5. At five labels the only nonbipartite triangle-free
target is the pentagon C₅.

Read the following 81-label word in base-three vertex order,
with the least significant ternary coordinate first:
```text
100401211434324010044040103344243100123233234230134344211032322010142121103421210
```
An ambient edge is red when its labels differ by ±1 modulo 5.
This gives **369 red edges**. Of the 864 original triangles,
233 have one red edge and 631 have two; thus none were missed
and none became red. The red graph has no nontrivial translation
stabilizer (the exact linear phase index for this particular
red graph is 81). It uses five labels nevertheless. In particular,
the number of distinct labels is genuinely different from the
index of the period subgroup. It is not a proper coloring of G:
69 original edges have equal endpoint labels, none of them red.

The witness was found by finite local search. Its validity and
the lower bound do not depend on the success probability of that
search. The physical edge count here is not a least five-label
edge budget, and does not improve the unrestricted 222–225 range.

## Solving and checking the smaller instance

The search constraint for each original triangle is that at least
one of the three label pairs be adjacent in C₅. This is on
vertices, not on named edge directions. It does not require the
previous 225-edge red graph to map to C₅. In fact that **specific**
red graph cannot be mapped to C₅: its red subgraph on vertices
[42,46,51,61,66,69,71,76,79] includes the edges in the verifier
below, written in zero-based local indices. A homomorphism C₅→C₅ is an isomorphism: a five-step closed walk
in C₅ must go around in one direction. In local zero-based indices,
the first two cycles (0,2,1,7,8) and (0,5,4,7,8) share the same
oriented tail. Their images force vertices 2 and 5 to have the
same label. But (0,2,3,6,5) is another red pentagon, on which
all five labels must differ. The verifier also checks this
independently by a complete small search. Thus the five-label rule finds a different witness rather than
just renaming the previously optimized one.

```js
const W="100401211434324010044040103344243100123233234230134344211032322010142121103421210",
 S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,x)=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3));
const add=(x,y)=>V[x].reduce((s,u,i)=>s+(u+V[y][i])%3*3**i,0),
 neg=x=>add(x,x), dirs=new Set(S.flatMap(s=>[s,neg(s)]));
const adj=(x,y)=>dirs.has(add(y,neg(x))),
 near=(x,y)=>[1,4].includes((x-y+5)%5),red=(x,y)=>near(+W[x],+W[y]);
if(W.length!==81)throw Error("word");
let count=0, same=0,H=[0,0,0,0];
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(adj(x,y)){
 count+=+red(x,y);same+=+(W[x]===W[y]);
 for(let z=y+1;z<81;z++)if(adj(x,z)&&adj(y,z))
  H[+red(x,y)+ +red(x,z)+ +red(y,z)]++;
}
const periods=V.flatMap((_,p)=>V.every((_,x)=>
 S.every(s=>red(x,add(x,s))===red(add(x,p),add(add(x,s),p))))?[p]:[]);
if(count!==369||same!==69||H.join()!=="0,233,631,0"||periods.join()!=="0")
 throw Error(JSON.stringify({count,same,H,periods}));
const A=[42,46,51,61,66,69,71,76,79],
 E=[[0,2],[0,5],[0,8],[1,2],[1,7],[2,3],[3,6],[4,5],[4,7],[5,6],[7,8]];
const R=["000001011","010001001","101100000","000100011","110000100",
 "110001001","000110100","001010001"];
function known(a,b){
 const d=add(b,neg(a));let i=S.indexOf(d);
 if(i<0){i=S.indexOf(neg(d));a=b;} 
 if(i<0)return false;
 const [x,y,z,t]=V[a];
 return R[i][(x+y)%3+3*((x+z+t)%3)]==="1";
}
if(E.some(([a,b])=>!known(A[a],A[b])))throw Error("not an old red edge");
const C=[0];
function extend(i){
 if(i===A.length)return true;
 for(let q=0;q<5;q++){
  C[i]=q;
  if(E.every(([a,b])=>b>i||near(C[a],C[b]))&&extend(i+1))return true;
 }
 return false;
}
if(extend(1))throw Error("the old red core has a pentagon map");
console.log({count,same,H,periods});
```

## Exact five-label cost under Cartesian products

For any graph G define c₅(G) as the least number of red edges among
labelings into the fixed C₅ target that hit every triangle of G
(or infinity if no such labeling exists). For nonempty finite
graphs G,H, triangles of the Cartesian product are wholly contained
in one factor layer, and its edges partition into those layers.
Every labeling gives the lower bound
|H|c₅(G)+|G|c₅(H). This bound is always attained when finite:
take optimal labels f(g), h(x) and assign f(g)+h(x) modulo five to
vertex (g,x). Every layer differs from its optimal factor labeling
only by a rotation, which changes no target adjacency.

So the exact minimum, not merely feasibility, is additive with
fiber weights. In particular Cartesian products of the 81-board
with ternary Hamming graphs give an infinite family whose minimum
triangle-free target size remains five. Restricting to one 81-board
layer preserves the four-label obstruction. Each additional
K₃ factor costs one red per triangle in that factor, attained
by the labels 0,1,3. The red budget upper bound for d factors
is 369·3ᵈ+81d·3^(d−1); the same expression with the unknown
c₅ of the 81-board in place of 369 is exact.

## Three marked comparisons

- [Four-site clone stability](https://github.com/eliottcassidy2000/math/blob/5b695199583707a5fa978c26b6e912e7611bc324/05-knowledge/results/hadamard_erdos151_clone_stable_four_site_equality_patterns_20261212.md)
  distinguishes a compact constraint from one compatible with
  a specified family of identifications. Here the cyclic word
  is compact but not compatible with period identifications.
- [Cyclic pentagon seams](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
  use C₅ as one of 12 local edge states. Here C₅ is the fixed
  five-label target, and it eliminates the need to carry
  named directions without requiring a linear quotient.
- [Petersen and metagraph marks](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61)
  keep adjacency separate from cardinality; likewise five labels
  are not enough by count alone, but precisely with the bounded
  girth and adjacency of the odd pentagon.
