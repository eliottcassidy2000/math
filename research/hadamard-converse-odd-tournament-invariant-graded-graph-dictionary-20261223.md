# Converse-odd tournament invariants have an undirected graph degree dictionary

Circular pass 37, directory 000199. Read source introduction; independent Boolean orbit geometry, not a coin-flipping protocol or coalition construction.

Write arc signs x_ij=-x_ji, x_ij∈{±1}. Every real function of a labelled tournament has a unique multilinear expansion in the independent x_ij for i<j. Relabeling the vertices acts on monomials by signed permutation of the edge subsets; global converse multiplies a monomial of degree m by (-1)^m.

An unlabeled simple graph H on at most n vertices is **admissible** if every automorphism of H reverses an even number of its edges, where each edge was oriented arbitrarily beforehand. The parity is independent of the initial orientation, because changing one orientation contributes twice to each automorphism's sign ratio. Isolated vertices make no difference. In the space of degree-m isomorphism-invariant tournament polynomials, each admissible m-edge graph contributes exactly one basis line; every inadmissible graph contributes zero. Indeed an orbit of monomials has a one-dimensional invariant sum iff its stabilizer has trivial sign; otherwise a stabilizer element negates the coefficient and forces it to vanish. Distinct graph orbits have disjoint monomial supports. Consequently the number of non-self-converse isomorphism-class PAIRS of tournaments at n equals the sum of admissible graph counts across all odd degrees. This is not a correspondence between individual graph types and individual tournament pairs; it is a graded linear dictionary.

**The first odd degrees.** Degree one is absent. At degree three the only admissible graph is K_1,3, giving the cubic score invariant ∑_v (∑_{u≠v}x_vu)^3 (up to scale, since the sum of scores is zero). Triangle and 3-edge path have an odd reversing automorphism; disconnected graphs have a K2 component. At degree five, the admissible connected graphs are exactly C4 with one leaf (five vertices) and four of the six trees on six vertices. There is one disconnected graph, P3 plus K_1,3 (seven vertices). Thus stable degree-five dimension is six. In degree seven, stable dimension is 52: connected counts are 8,15,19 on 6,7,8 vertices; disconnected counts from 2+5,3+4,2+2+3 edges are 5,4,1. Admissibility is componentwise because isomorphic components can be given transported orientations.

Full odd-degree census at small n:
```
n  nonzero dimensions by degree               total
3  none                                       0
4  3:1                                        1
5  3:1,5:1                                    2
6  3:1,5:5,7:8,9:6,11:2                       22
7  3:1,5:6,7:23,9:56,11:61,13:31,15:6         184
```
At n=5 this explains the two paired-converse pairs by just two polynomial axes, degree three and degree five. The self-converse classes themselves contribute no odd functions. At n=6 the higher layers appear abruptly; neither raw score nor the first higher motif can explain the whole converse distinction. The 64 rooted switching addresses are a separate model from this full labelled arc polynomial; no identification is claimed.

Replay (exact integer orbit masks, all labelled edge subsets; n<=7):
```js
function hist(n){
 let E=[],I=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){I[i][j]=I[j][i]=E.length;E.push([i,j])}
 let ps=[];
 function perm(a,l){if(l===n){let idx=[],flip=[];for(let [i,j] of E){idx.push(I[a[i]][a[j]]);flip.push(a[i]>a[j])}ps.push([idx,flip]);return}
  for(let j=l;j<n;j++){[a[l],a[j]]=[a[j],a[l]];perm(a,l+1);[a[l],a[j]]=[a[j],a[l]]}}
 perm([...Array(n).keys()],0);
 let seen=new Uint8Array(1<<E.length),out={};
 for(let mask=0;mask<(1<<E.length);mask++){if(seen[mask])continue;let edges=[];
  for(let i=0;i<E.length;i++)if(mask>>i&1)edges.push(i);
  if(edges.length%2===0)continue;let good=true;
  for(let [idx,flip] of ps){let m=0,s=0;for(let i of edges){m|=1<<idx[i];s^=flip[i]}
   seen[m]=1;if(m===mask&&s)good=false}
  if(good)out[edges.length]=(out[edges.length]||0)+1;
 }return out
}
for(let n=3;n<=7;n++)console.log(n,hist(n));
```
For the stable small-degree counts enumerate connected labeled m-edge graphs on up to m+1 vertices and apply the exact same automorphism sign test, then combine components with no K₂. The lists above came from that separate connected census.

Archive: affine Boolean gates to directed-cycle trade spectra (graph basis of an algebraic condition), biased Boolean compression of trace fibers (small named basis instead of full cube), Boolean staircase intervals and independent sets (shape support controls an invariant). Shannon's latest 4→5 tournament carry rank transition and Gauss's edge-sized partition feature geometry identify independent ways the physical arcs organize a smaller invariant bank. Here the converse pair count itself is decomposed by exact multilinear degree.
