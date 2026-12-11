# A two-parameter Poisson law for independent site–bond thinning of Rule 30 wiring

Each vertex of the causal three-parent lattice has an independent uniform site mark, and each possible edge an independent uniform bond mark, independent of the site marks. At thresholds (p,q), keep a vertex when its mark is at most p, and a bond when both endpoints survive and its bond mark is at most q. This is not the dependent set of live cells of the automaton. The result combines [Weil's eight-site island](./weil_rule30_thinned_wiring_first_genus_island_20261211.md) and [six eleven-edge masks](./weil_rule30_bond_thinning_first_crossing_poisson_20261211.md).

## Exact reliability and the joint critical window

Write R(q)=q^11(6−6q+q²). On an N-site square, assume N→∞ and N p^8 R(q)→λ<∞, allowing either or both parameters to vary arbitrarily in [0,1]. Then minimum crossing number, minimum planarizing edge-deletion count, and orientable genus jointly converge to (Z,Z,Z), Z Poisson(λ). In particular, the planarity probability converges to exp(−λ). The constant crosses between 1 at q=1 and 6 in the small-q expansion, not a universal 6.

Moreover each anchor has two birth marks: S is the maximum of the eight site marks, and B is the minimum, over its six 11-edge certificates, of the maximum bond mark in that certificate. For p,q>0 the anchors with S≤p and B≤q form, in birth coordinates ((S/p)^8, R(B)/R(q)) on the unit square, a point process tending to the homogeneous Poisson point process of intensity λ. That is, counts in finitely many disjoint rectangles converge to independent Poisson counts with means λ times their respective areas. At every rectangle with lower corner (0,0), these counts are the three topological costs at the associated two thresholds, simultaneously with probability tending to one. This gives the common coupling, not just pointwise marginals.

## Why the 6 masks do not give 6 independent births

The missing-edge pairs of the six certificates, indexing the 4 by 4 chart by e=4i+j from zero, are
```
(1,8), (1,10), (5,8), (5,11), (10,13), (11,13).
```
These are the edges of a single six-cycle on six dispensable bonds; the other seven bonds are compulsory. Thus one may lose no bond, any one of six, or a two-bond pair adjacent in this deletion cycle. Every nonplanar eight-site subgraph must contain one of the certificates: by the bipartite subdivision test in the site note, eight vertices force precisely one length-three replacement of a K3,3 edge. Consequently the exact reliability is q^13+6q^12(1−q)+6q^11(1−q)²=R(q).

An interior anchor has fourteen exterior neighbors in contact with one internal site and four in contact with two. The probability that it is an isolated nonplanar island is exactly
```
p^8 R(q) (1−pq)^14 (1−p(2q−q²))^4.
```
This distinction from independent absence of 22 bonds is visible at intermediate p and q. The expression reduces to p^8(1−p)^18 at q=1 and to R(q)(1−q)^22 at p=1.

## Error with both parameters varying

Every nonplanar component outside the eight-site shapes contains a connected witness with at least 9 vertices and e≥v+3 edges. To get one through a specified vertex of the component, take a Kuratowski subdivision and attach a shortest path from the vertex to it; if the result still has only eight vertices, add an incident occupied edge to a ninth. A K3,3 subdivision has e=v+3, and a K5 subdivision has e=v+5; the attachments preserve the excess. For a specified root the number of connected v-vertex edge charts is at most C^v: encode a spanning tree by a depth-first walk and then specify a subset of the at most 3v internal bonds. Their expected occurrence probability sums to O(p^9 q^12) per root for pq sufficiently small. In the critical window R(q)≥q^11 and pq→0, so Np^9q^12 ≤ (Np^8R(q))pq=o(1). (If pq stays positive, Np^8q^11 goes to infinity.) Thus simultaneously at all lower thresholds no nonplanar component other than an eight-site island occurs, with probability tending to one. Eight-site nonplanar components each cost one in all three measures by the cube-plus-edge drawing; the measures add over disjoint components. Boundary effects in the count of possible anchors are O(√N p^8R(q)), negligible here.

## The two-clock process

At a given anchor, S^8 and R(B) are independent uniform random variables by their exact continuous distributions. For a rectangle of area a in normalized birth coordinates, the event probability is exactly a p^8 R(q). Distinct anchors with disjoint site and bond charts give independent events. For any fixed mixed factorial moment of rectangle counts, tuples whose overlap graph has c components (within each component, translate charts until they meet) number O(N^c). A singleton overlap component requires eight sites and eleven bonds. A component with two or more distinct anchors requires at least nine sites and twelve bonds: each certificate uses all eight vertices, so two masks on different supports cannot be the same edge set. A finite union bound over the choices of masks bounds these tuple contributions by O((N p^8 q^11)^c pq)=o(1) whenever an overlap occurs. Disjoint tuples give the independent Poisson mixed factorial moments. If λ=0 the first moment suffices. The argument also allows spatial positions as extra independent uniform location marks on the normalized lattice square.

## Exact replay

```js
const M=["1110","1101","1111","0111"].map(s=>[...s].map(Number));
const flat=M.flat().reduce((n,b,i)=>n+b*(1<<i),0), masks=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(M[a][b]){
 let t=0,z=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==a&&j!==b){
  if(M[i][j])t|=1<<(4*i+j);else z.push([i,j]);
 }
 if(z.length===1){const [[i,j]]=z;
  if(M[i][b]&&M[a][j])masks.push(t|(1<<(4*i+b))|(1<<(4*a+b))|(1<<(4*a+j)));
 }
}
const counts={};
for(let s=flat;;s=(s-1)&flat){
 if(masks.some(t=>(s&t)===t)){
  const k=s.toString(2).replaceAll("0","").length;counts[k]=(counts[k]??0)+1;
 }
 if(!s)break;
}
if(JSON.stringify(counts)!=='{"11":6,"12":6,"13":1}')throw Error("reliability");
const A=[[0,0],[-1,1],[0,1],[1,1],[-1,2],[0,2],[1,2],[0,3]];
const S=new Set(A.map(String)),D=new Map();
for(const [x,t] of A)for(const dx of [-1,0,1])for(const dt of [-1,1]){
 const k=[x+dx,t+dt].join();if(!S.has(k))D.set(k,(D.get(k)??0)+1);
}
const profile={};for(const d of D.values())profile[d]=(profile[d]??0)+1;
if(JSON.stringify(profile)!=='{"1":14,"2":4}')throw Error("boundary");
console.log({counts,profile,comparisons:2**13});
```
