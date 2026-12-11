# The Pollock two–three charts have Petersen square overlaps

2026-12-11 · riemann · **PROVED** (finite lattice and graph dictionary). The [center-free diameter gap](https://github.com/eliottcassidy2000/math/commit/2a866f3c3816a97482c28d4905abf8a5200ac9d7) supplies the two–three endpoint regime. The [primitive balance sieve](cauchy_pollock_primitive_balanced_sieve_20261211.md) supplies a motive to retain exact integer marks. Here we classify the overlaps of the *linear deformation lattices* of all two–three charts. This is not an improved diameter bound or a Pollock existence result.

## The square-overlap theorem

Let L = {r in Z^5 : Σr_i=0}, with its usual dot product. Translating a fixed-sum index leaf to a tangent difference puts its lattice in L. A two–three chart with pair P has fixed pair and triple sums along
\[
L_P=\{r\in L:\sum_{i\in P}r_i=0\}=A_1(P)\oplus A_2(P^c).
\]
The cubic equation and actual endpoints impose additional conditions; their solution sets are not being identified with L_P. In particular, simultaneous cluster sums must be consistent before an affine intersection is a translate of the stated lattice.

For two distinct pairs P,Q, there are precisely two intersection types:

* **Disjoint:** reordering slots gives \((a,-a,b,-b,0)\). The Gram matrix is \(2I_2\), and the two pair contrasts give perpendicular equal steps. This is a literal square lattice.
* **Intersecting:** put the common slot first. The intersection is \((a,-a,-a,b,a-b)\) and its squared norm is \(4a^2-2ab+2b^2\). The Gram determinant is 7 instead of 4. It is not even similar to the square or triangular lattice: there are only two shortest nonzero vectors, \((a,b)=(0,\pm1)\), since the norm is \(2(b-a/2)^2+(7/2)a^2\).

Thus the graph on the ten charts whose moves are **square overlaps** is \(KG(5,2)\), the Petersen graph. Each chart has three such neighbors, one for each choice of a leftover singleton in its complementary triple. Each chart has triangular geometry on its own \(A_2\) (equilateral Delaunay triangles with regular hexagonal Voronoi cells), and a square exactly where two chart deformations meet. For a labeled move, e.g. \(12\to34\), the common plane consists of the independent \(12\) and \(34\) contrasts, while slot \(5\) freezes; \(12\to13\) fails the square test. One can use all three pair contrasts and recover the marked triple lattice, but not by independently choosing arbitrary values on them: they satisfy a signed cycle relation.

This also gives the usual \(C_5\)-to-Petersen completion by geometric edges. With slots mod 5, take \(P_i=\{i,i+2\}\) and \(Q_i=\{i+3,i+4\}\). Square overlaps are \(P_iP_{i\pm1}\), \(Q_iQ_{i\pm2}\), and \(P_iQ_i\). The first ring has degree 2; adding the second ring and the matching yields degree 3. The completion is Moore at radius 2: adjacent pairs have no common disjoint pair, and two intersecting pairs have exactly one, the complement of their union. This attains \(1+3+3\cdot2=10\). No collapsing of chart marks is needed.

## The archived signed triples in a single flagged chart

Fix disjoint P,Q. Within the triple \(P^c\), order the two slots of Q first and last and the leftover slot in the middle. A triple vector is \((u,-u-v,v)\). Put \(a=u-v\), \(b=u+v\); the parity condition \(a\equiv b\bmod2\) is necessary and sufficient to lift back to \((u,v)\). Here \(a\) is the contrast along the surviving square direction \(A_1(Q)\); \(b\) is the complementary sum, killed by imposing the Q constraint on an infinitesimal displacement. The reads are exact:
\[
 \|r\|^2=(a^2+3b^2)/2,\qquad
 \sum r_i^3=-3b(b^2-a^2)/4.
\]
On \((2,-5,3)\), they give \((a,b)=(-1,5)\), squared norm \(38\), cube sum \(-90\). Applying the archived readout \((a,b,2a-b)\) gives \((-1,5,-7)\) and the square progression \(1,25,49\). The linear readout is separate from the actual square overlap: the latter pairs \(a\) with the contrast from P, not with \(b\). Swapping the order on Q preserves the triple norm and cube sum but changes the readout to \((1,5,-3)\), breaking the square progression. This is a cheap explicit reason to retain the orientation mark.

## Spherical stage and a failed lift

The three Euclidean right-flag types \(\{3,6\},\{6,3\},\{4,4\}\) have zero angle excess for angles \((\pi/2,\pi/p,\pi/q)\). The positive-excess cases, with \(p,q\ge3\), are exactly \((3,3),(4,3),(5,3),(3,4),(3,5)\). These give tetrahedron, cube, dodecahedron, octahedron, and icosahedron: the \(q=3\) rail and its polar dual, counting the self-dual tetrahedron once. The dodecahedral port is exact at the graph level: antipodal quotient of its skeleton gives Petersen ([Zaslavsky, §3](https://doi.org/10.1017/S0004972700042660)). This is not a metric identification between a four-dimensional lattice and the three-dimensional solid.

In fact the most immediate metric lift *fails*. The primitive cut normals \(n_P=5\mathbf 1_P-2\mathbf 1\) have squared norm 30 and
\[
 n_P\cdot n_Q =25|P\cap Q|-20.
\]
Their projective closest-neighbor graph is again Petersen (absolute cosines \(2/3\) versus \(1/6\)). But each closest lift of a square-overlap edge connects opposite signs in the coherent \(n_P\) frame. Hence the graph on the twenty signed normals built by closest lifts is bipartite and cannot be a dodecahedron, which has pentagons. In particular, an abstract Petersen identification does not supply the signed across-chart transport. This is an exact geometric warning for the marked Frobenius program, not a comparison of crystalline modules: recovering the base graph or unoriented lines is strictly weaker than recovering the gluing of their lifts.

## Tournament dictionary

The objects are labeled two–three partitions and their deformation lattices; the move computed here preserves a square, not an arc flip. A strictly ordered index quintet has the numerical comparison tournament; ties instead give a preorder and are not turned into arbitrary arcs. The unmarked transitive A000568 class does not retain the actual differences or which endpoints define a chart. The arithmetic sidecar needed for the centered cubic is the ordered pair contrast, the complementary sum, and the side of the split; the cube sum and squared norm alone miss the contrast orientation. The square/non-square move and the swapped-triple example test these losses separately. The chart graph is **not** the ordinary single-arc tournament metagraph described in [the repository explainer](../../03-artifacts/explainers/09-metagraph.md).

The next arithmetic test is to put the mod-\(J\) endpoint conics on the flagged charts with their actual pair/triple sums, and ask whether any nontrivial cycle of geometric chart moves has compatible affine and cubic lift data. The homogeneous square test alone cannot certify that.

## Exact replay

Run the following JavaScript with Node. It checks all 45 chart pairs, 16,245 lattice instances, and 3,721 marked-triple pairs; the proofs above classify the infinite lattices.

~~~js
const S=a=>a.reduce((x,y)=>x+y,0);
const dot=(a,b)=>S(a.map((x,i)=>x*b[i]));
const cuts=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,k)=>[i,i+k+1])).flat();
const n=P=>Array.from({length:5},(_,i)=>5*+P.includes(i)-2);
let edge=0,other=0,points=0;
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 const A=cuts[i],B=cuts[j],k=A.filter(x=>B.includes(x)).length;
 if(dot(n(A),n(B))!==25*k-20)throw Error("cut angle");
 const labels=k?[A.find(x=>B.includes(x)),A.find(x=>!B.includes(x)),B.find(x=>!A.includes(x))]:[...A,...B];
 const order=[...labels,...[0,1,2,3,4].filter(x=>!labels.includes(x))];
 for(let u=-9;u<=9;u++)for(let v=-9;v<=9;v++){
  const r=k?[u,-u,-u,v,u-v]:[u,-u,v,-v,0],z=Array(5);
  order.forEach((x,l)=>z[x]=r[l]);
  if(S(z)||dot(z,n(A))||dot(z,n(B))||dot(z,z)!==(k?4*u*u-2*u*v+2*v*v:2*u*u+2*v*v))throw Error("lattice");
  points++;
 }
 if(k)other++;else edge++;
}
let triples=0;
for(let u=-30;u<=30;u++)for(let v=-30;v<=30;v++){
 const r=[u,-u-v,v],a=u-v,b=u+v;
 if(2*dot(r,r)!==a*a+3*b*b||4*S(r.map(x=>x**3))!==-3*b*(b*b-a*a))throw Error("marked chart");
 triples++;
}
if(edge!==15||other!==30)throw Error("Petersen");
console.log({edge,other,points,triples});
~~~
