# Ternary Cayley #151 through degree 20: the missing rank is one marked cycle

Complete [the rank-four calculation](./euler_erdos151_ternary_degree_twenty_rank_four_nine_phase_templates_20261212.md), [the four-relation theorem](https://github.com/eliottcassidy2000/math/blob/f558c3d7b8e1dd600bfcfde3c6b069ae2eeaa2dd/05-knowledge/results/kaczynski_erdos151_ternary_four_relations_all_orders_20261212.md), and [the degree-eighteen theorem](https://github.com/eliottcassidy2000/math/blob/06749f4d7a2d09b711aa6b138e1e368d1067050f/05-knowledge/results/kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md). **Every K4-free Cayley graph on an elementary abelian 3-group of degree at most 20 satisfies Erdős #151.** The missing rank-five, ten-direction case has an analytic reduction, not a wider rank-five census. More generally, every K4-free connected direction-triangle system with m directions and c independent linear relations, where m=2c or 2c+1, admits an edge selector of translation index at most nine, at arbitrary size. Here connected means connected under mixed triangles on the direction labels, not just connected as a graph on group vertices.

## 1. Short relations of minimum possible excess

Write directions for opposite step pairs and consider the hypergraph whose edges are triples of distinct directions that support a triangle. These are precisely 3-element linear circuits: over F3 every nonzero coefficient is ±1. Each direction also has its own pure line triangles. Different components of the direction hypergraph share no triangle, so edge colors can be chosen independently for them on cosets of their own spans. Long linear relations between components are irrelevant to the numerical edge-selector problem (but can obstruct using one common phase on all components).

In a connected component, start at a direction and pick mixed triangles, each meeting the current set and adding at least one new direction, until all m are reached. Each chosen relation is independent of earlier ones, because it has a nonzero coefficient in a new column. Each adds at most two directions. With m=2c or 2c+1 this forces exactly c relations, hence a basis of the entire relation space. The incidence graph of the chosen rows and selected directions is connected with 3c edges and m+c vertices. It is a tree for m=2c+1 and unicyclic for m=2c.

There cannot be any additional mixed triangle in a K4-free graph. To prove it, a relation built from k chosen rows has nonzero coefficient on every column incident to exactly one of those rows. If there are u columns touched, their induced incidence subgraph has 3k edges and u+k vertices, so u>=2k in the unicyclic case and u>=2k+1 in the tree case. The number of singly touched columns is at least 2u−3k. Thus k>=4 cannot yield a 3-term relation. Two distinct rows share at most one column (two shared directions and two different third directions would be all four lines in a plane, giving K9), so k=2 cannot either. For k=3 a new relation can only arise in the unicyclic case from a six-cycle of three rows and three shared directions: there are exactly three singly touched and three double-touched columns, and the latter must cancel. Choose representatives a,b,c on the shared directions so the cancelling differences are a−b, b−c, c−a, each equal up to sign to one remaining tail direction. Then 0,a,b,c make a K4, impossible. This excludes additional mixed triangles, including those coming from long arithmetic relations.

## 2. Color the core, then attach the trees

The incidence tree can be colored by adding each ternary plane along one old direction. In the unicyclic case peel off the trees. The cyclic core has ℓ shared directions and ℓ leaves, where ℓ>=3, the shared directions form a linear basis of its span, and leaf i is e_i+s_i e_(i+1) after normalizing projective signs, with s_i=±1. This follows directly by writing the quotient by the chosen relation rows: each cyclic row solves for its one private leaf, and each outward tree row adjoins two directions with exactly one new relation. There are no other equations by the basis argument above.

For an even cycle, assign the shared basis directions alternating images A=(1,0), B=(0,1) in the phase plane. Give an A-direction red precisely when the starting first coordinate is zero, and a B-direction red precisely when the starting second coordinate is zero. On a plane with one direction of each kind, the two old colors depend only on their own coordinates. Thus the two routes to a diagonal induce the *same* unordered pair of old colors. There is no incompatible individual edge, and no pure diagonal line is forced monochromatic since it traverses all three old coordinate values and each old word is nonconstant. Extend the diagonal independently along each line. This works for either sign and either order of the two rails.

For an odd cycle alternate A,B up to the last shared direction, and assign the last direction C=A+B. Only the seams (B,C) and (C,A) are left. The table below gives the C-word and the two leaf words for all four choices of signs. A word is indexed by starting phase x+3y, and the designated leaf direction is the first named direction plus sign times the second. The numbers of possible C-words are 27,26,26,23 respectively, by the exact two-direction seam test; only one is needed.

| sign for (B,C) | sign for (C,A) | C word | BC leaf | CA leaf |
|---:|---:|---|---|---|
| + | + | 111000000 | 000111000 | 000111111 |
| + | − | 111000000 | 000111000 | 000111111 |
| − | + | 100100100 | 101101101 | 010010010 |
| − | − | 000011010 | 110010110 | 111000101 |

For every plane attached outward along one old direction t, choose the image of its new independent direction linearly independent of the nonzero image of t. The phase map is then injective on that plane. Its three prescribed t-triangles are disjoint and can be extended without changing their words: give real labels respecting the desired acyclic order on each prescribed transversal, and use the cyclic part-order comparison rule described in the [relation theorem](https://github.com/eliottcassidy2000/math/blob/f558c3d7b8e1dd600bfcfde3c6b069ae2eeaa2dd/05-knowledge/results/kaczynski_erdos151_ternary_four_relations_all_orders_20261212.md#repeated-dual-marks-the-protected-seam-also-needs-only-two-phases). Reuse each extension on equal phase labels. This keeps the translation index at most nine. There are no hidden mixed triangles to reconcile by Section 1.

## 3. Degree 20 and exact template check

At ten directions, spans of dimension at most three must select a whole projective line and are excluded. Rank four is covered by the 30 explicit templates; ranks at least six have at most four relations. At rank five, if mixed triangles disconnect the directions, every component has at most nine directions and the degree-eighteen theorem colors it separately. If they connect, c=5 and m=10, so the unicyclic theorem applies. Keeping the red edges and every edge in no triangle yields the required triangle-free spanning comparison, so its independence guarantee gives the numerical #151 bound.

```js
const V=[0,1,2,3,4,5,6,7,8], plus=(u,v)=>(u%3+v%3)%3+3*((u/3|0)+(v/3|0))%9;
const neg=u=>plus(u,u), diff=(u,v)=>plus(u,neg(v));
const A=1,B=3,C=4,H="100100100",J="111000000";
function verify(a,b,s,U,Vv,W){
 const e=plus(a,s===1?b:neg(b)),D=new Map;
 [a,b,e].forEach((x,i)=>{D.set(x,[i,0]);D.set(neg(x),[i,1]);});
 const words=[U,Vv,W];
 function bit(x,y){const [i,r]=D.get(diff(y,x));return words[i][r?y:x];}
 let n=0;
 for(let x=0;x<9;x++)for(let y=x+1;y<9;y++)for(let z=y+1;z<9;z++)
  if(D.has(diff(y,x))&&D.has(diff(z,x))&&D.has(diff(z,y))){
   if(bit(x,y)===bit(x,z)&&bit(x,y)===bit(y,z))throw Error([s,x,y,z]);n++;}
 if(n!==27)throw Error(n);
}
for(const [a,b,Cword,X,Y] of [
 [1,1,"111000000","000111000","000111111"],
 [1,-1,"111000000","000111000","000111111"],
 [-1,1,"100100100","101101101","010010010"],
 [-1,-1,"000011010","110010110","111000101"]
]){verify(B,C,a,J,Cword,X);verify(C,A,b,Cword,H,Y);}
console.log("All eight marked ternary plane seams pass");
```
