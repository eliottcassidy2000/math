# The second symmetric read recovers the hidden tetrahedral coupling

**PROVED, generically, on every connected simple bipartite support G**
with at least three vertices. In the [four-row tetrahedral seam](hardy_tetrahedral_pair_seams_bipartite_contraction_20261211.md),
a block of two normalized linear factors sits at each graph vertex.
Each incident edge supplies one variable, and its two endpoint blocks
give a variable simplex of four factors. The product fiber contains
two independent binary phase registers, one on each side A,B of G.
For any probability mixture of valid gluings, the expected second
elementary symmetric polynomial of the **four rows**, together with
their fixed product, determines the full joint mixture. The expected
ordinary sum cannot determine its coupling. No perfect matching,
cycle, or equal side size is required.

Let a=|A|, b=|B|. In the second elementary read the new affine dimension
at variable degree k≥1 is exactly

    ∑_(i+j=k, i,j both even) binom(a,i) binom(b,j).

In particular genuinely mixed interactions first occur at degree four
when both sides have at least two blocks. On a six-variable ring
(a=b=3), the first read gives only six affine mixture coordinates:
the second gives six at degree two and another nine at degree four.
Unlike a generic existential choice, the proof supplies a single
explicit pattern of positive integer incidence weights at most 2.

## The square closing relation retains the cross term

Let the two rows using the A palette be P_0,P_1 and those using the
B palette Q_0,Q_1. The product identifies all distinct normalized
linear factors. For a connected bipartite support its two palette
classes are forced, up to interchanging the whole classes, by
complementarity at each edge. Write F_A=P_0+P_1 and F_B=Q_0+Q_1.
In any pure gluing,

    e_2(P_0,P_1,Q_0,Q_1) = P_0 P_1 + Q_0 Q_1 + F_A F_B.

The first two terms are fixed products over the factors on their
own graph side, known independently of the gluing. Thus this read
supplies the expectation of F_A F_B. It is a within-sample
mixed product, not the product of the expected sums. By
[Newton's second identity](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=35),
it also equals half of the square of the total sum minus the
sum of the individual squares, pointwise. Merely averaging
those individual squares does not recover the coupling.
This is a precise sum/product/square closure in the retained
arithmetic record, not an identification of three operations
with Euclidean lengths.

On side A each sign word is modulo common reversal, and likewise on B.
Let S_v be the sum of the two factors at v, D_v their difference.
The expansion of F_A F_B assigns the joint even moment
E[ε_J η_K], for J⊂A and K⊂B both even, to the tensor polynomial
(up to the same nonzero global scale)

    (∏_(v∈J∪K) D_v) (∏_(v∉J∪K) S_v).

Its lowest possible variable degree is |J|+|K|: D_v is linear
without a constant and every S_v has constant 2.
The nonconstant even products are a basis for the joint phase
contrast functions. It remains to check that the leading
homogeneous polynomials at each grade are independent despite
their overlapping edge variables.

## One repeated root-edge marker is harmless

Choose a spanning tree and a root edge uv. Both u and v mark
that edge. Every other vertex marks its first tree edge toward
the root edge. Thus exactly one mark is repeated, at opposite
sides of the bipartition. Set the two factors at any vertex
to have coefficient 1 on all its incident edges except that
one factor has coefficient 2 on its marked edge. Both factors
retain the prescribed support, and D_v is ± the marked
variable. Distinct vertices in a connected simple graph on at
least three vertices have distinct incidence supports, so the
normalized factors are still all distinct.

In the leading homogeneous term of each displayed tensor,
every chosen vertex contributes its marked variable. A resulting
monomial therefore identifies all chosen vertices except
possibly the endpoints of the root edge. Its exponent on the
root edge is 0,1, or 2. For exponent one, the requirement that
each side have even cardinality identifies which endpoint was
chosen: all other chosen vertices are already known. Thus
every tensor at a fixed grade has its own nonzero leading
monomial, including on trees with no perfect matching. This
is an injective diagonal minor at the stated positive
assignment. The corresponding minors are polynomials in the
factor coefficients, so they remain simultaneously nonzero
off a proper algebraic exception; one may also perturb to make
both coefficients differ at every incidence.

Starting at degree two and subtracting already recovered terms,
read each grade by its independent leading matrix. The degree
count is exactly the number of nonconstant basis functions
of that grade, since higher moments vanish below it. Inverting
the full even Walsh basis recovers the complete joint law.
For a one-edge graph the unordered gluing fiber is already a
singleton; no such coefficient separation is needed.

## Lineage and check

The [cyclic first-read proof](ramanujan_tetrahedron_ring_mixture_even_contrast_separation_20261211.md)
shows how far the ordinary sum can go on rings: both marginals,
not their correlation, even with every coefficient. The present
argument works on general connected bipartite supports because one
repeated marker is enough, and is decoded by the two even-sign
conditions. [S72's marked cyclic alignment](../../00-navigation/S72.md)
makes the related distinction between pair data and a common
global alignment. The archived [arithmetic tetrahedron](f_g_tournament_platonic_three_to_five_20261208.md)
requires retaining the cross term instead of redefining f or g;
the recovery here uses that retained term. This does not assert
a universal integer sum–product inversion.

Replay: twelve positive assignments on six graph supports,
including paths, an asymmetric tree, a double star and even
cycles; 38 exact coefficient-degree ranks and 5,279 monomial
rows over F_101. The all-incidence contrast checks are separate
from the explicit marked assignment used in the proof.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};
const mod=x=>(x%101+101)%101;
function rank(A,d){
 let r=0;for(let j=0;j<d;j++){
  const p=A.findIndex((x,i)=>i>=r&&x[j]);if(p<0)continue;
  [A[r],A[p]]=[A[p],A[r]];let a=1;while(mod(a*A[r][j])!==1)a++;
  A[r]=A[r].map(x=>mod(x*a));
  for(let i=r+1;i<A.length;i++)if(A[i][j]){
   const b=A[i][j];A[i]=A[i].map((x,k)=>mod(x-b*A[r][k]));
  }r++;
 }return r;
}
let checked=0,grades=0,monomials=0;
for(const [V,E] of [
 [5,[[0,1],[1,2],[2,3],[3,4]]],
 [6,[[0,1],[1,2],[1,3],[0,4],[0,5]]],
 [7,[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0],[3,6]]],
 [8,[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,0]]],
 [8,[[0,1],[1,2],[1,3],[0,4],[0,5],[5,6],[6,7],[6,4]]],
 [10,[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,8],[8,9]]]
]){
 const [a,b]=E[0],side=[],mark=[],Z=[a,b];side[a]=0;side[b]=1;mark[a]=mark[b]=0;
 for(let j=0;j<Z.length;j++)for(let e=0;e<E.length;e++)if(E[e].includes(Z[j])){
  const w=E[e].find(x=>x!==Z[j]);if(side[w]===undefined){side[w]=1-side[Z[j]];mark[w]=e;Z.push(w);}
  if(side[w]===side[Z[j]])throw Error("not bipartite");
 }
 if(Z.length!==V||new Set(mark).size!==V-1)throw Error("root mark");
 for(const noisy of [false,true]){
  const levels=new Map();
  for(let S=1;S<2**V;S++){
   let x=0,y=0;for(let v=0;v<V;v++)if(S>>v&1){if(side[v])y++;else x++;}
   if(x%2||y%2)continue;
   let poly=new Map([[0,1]]);
   for(let v=0;v<V;v++)if(S>>v&1){
    const f=new Map();
    for(let e=0;e<E.length;e++)if(E[e].includes(v)&&(noisy||e===mark[v])){
     for(const [j,b] of poly){const k=j+3**e;f.set(k,mod((f.get(k)??0)+b*(1+Number(noisy)*((3*e+v)%11))));}
    }poly=f;
   }
   const k=x+y,t=levels.get(k)??[];t.push(poly);levels.set(k,t);
  }
  for(const [k,cols] of levels){
   const rows=new Map();cols.forEach((p,j)=>{for(const [i,b] of p){
    const a=rows.get(i)??Array(cols.length).fill(0);a[j]=b;rows.set(i,a);
   }});
   if(rank([...rows.values()],cols.length)!==cols.length)throw Error([V,k,noisy]);
   grades++;monomials+=rows.size;
  }checked++;
 }
}
console.log({checked,grades,monomials});
```
