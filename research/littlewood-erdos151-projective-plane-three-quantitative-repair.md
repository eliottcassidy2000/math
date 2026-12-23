# PG(2,3) collinearity omission: 16 to 21 extra faces needed

2026-12-23. Inspired by the Fano omission veto, the affine-plane
nine-site selector, and the uniform-linear-space classification.
**New quantitative bound:** in the triangle palette on PG(2,3) where
all and only collinear triples are initially omitted, every selector
requires omitting at least SIXTEEN additional noncollinear triples.
There is an explicit coloring requiring only TWENTY-ONE additional
omissions. Thus the minimum repair size is in [16,21], not yet exact.
This is an actual finite Ramsey palette, not an unrestricted Erdős
#151 counterexample.

## 1. Exact spectral expression

The plane has 13 points and 13 four-point lines; each pair is on one
line, each point on four. Color all edges red/blue. Let e_i=d_red(i)-6.
By the mixed-corner identity the total number of mono triples is
52 + ||e||^2/2. There are 52 collinear triples in total. For each line
L let D_L be four minus its number of monochromatic triples, and
D=sum D_L. The number R of NONcollinear monochromatic triples is exactly

    R = D + ||e||^2/2.

For local red degrees d_(i,L) on K4, put a_L=mean(d_(i,L))-3/2
and b_(i,L)=d_(i,L)-mean(d_(i,L)), supported on line L.
Then e = A a + sum b_L, where A is the point-line incidence matrix.
Its exact Gram matrix is A^T A=3I+J (two distinct lines meet in one point).
Therefore ||A a||^2 >=3 sum a_L^2.

A homogeneous line has (D_L,a_L^2,b_L)=(0,9/4,0).
This immediately gives the zero-repair obstruction in a different way:
R=0 would imply all lines homogeneous but ||e||^2>=3*13*9/4>0.

## 2. Six local line patterns and marked collisions

For a nonhomogeneous line classify by D_L, a_L^2, and ||b_L||^2.
Let M_L=max|b_(i,L)| and J_L be the maximum restricted to its BAD
sites, defined by d_(i,L) nonzero modulo three. Exact K4 census
(or the six small edge-subgraph types modulo complement):

    class  D_L  a_L^2  ||b_L||^2  M_L  J_L   number of colorings
       0    0    9/4       0      0    0       2
       1    2    1         1      1/2  1/2    12
       2    3    1/4       2      1    1      24
       3    3    0         3      3/2  1/2     8
       4    4    1/4       0      0    0       6
       5    4    0         1      1/2  1/2    12

A crucial coincidence: the number of BAD local sites is EXACTLY D_L.
Class3 is a triangle or complementary star: only its three smaller
centered-degree magnitudes are bad. Thus D is the count of marked
bad point-line incidences across the plane.

At any point having exactly one bad incidence, e_i is nonzero modulo
three, so its squared defect is >=1. Let S count these singleton
points. If R<=R0, then S<=2(R0-D). At other bad points with q>=2 marked
incidences there are binom(q,2)>=q/2 intersecting pairs of bad lines.
Thus at least

    C=max(0,ceil((3D-2R0)/2))

distinct pairs of nonhomogeneous lines share a BAD point. Distinctness
uses the unique line intersection. It is not a scalar variance
estimate: the intersection is on the same marked bad position of
each line.

## 3. The certificate excluding R<=15

Set a profile vector x=(x_1,...,x_5), counts of each nonhomogeneous
line type. Let h=sum x_i and D=sum D_i*x_i. For each available unordered
pair of line types i,j the cross term of the norm squared of sum b_L
is at most 2 M_i M_j. For at least C of those named intersections
the stronger bound 2 J_i J_j applies. To obtain a valid upper bound,
allocate these C savings to the cheapest available pair categories.
The remaining cross terms may be overestimated; that is safe.

Scale squared norms by 4 so the computation uses integers.
The following code tests every profile with D<=15. It has no graph
search, no probabilistic estimate, and no floating-point comparison.
Each type record stores respectively D,4a^2,4||b||^2,2M,2J.
The bound tested is

    D + (sqrt(U)-sqrt(B))^2/8 > 15,

where U=4 times the lower bound on ||Aa||^2 and B=4 times the
upper bound on ||sum b_L||^2. U>B in all cases that survive
the collision count.

```js
const T=[
 {D:2,u:4,b:4,M:1,J:1},
 {D:3,u:1,b:8,M:2,J:2},
 {D:3,u:0,b:12,M:3,J:1},
 {D:4,u:1,b:0,M:0,J:0},
 {D:4,u:0,b:4,M:1,J:1}];
let total=0,collisionExcluded=0,checked=0;
function go(i,x,D){
 if(i<5){
  for(let a=0;D+a*T[i].D<=15;a++)go(i+1,x.concat(a),D+a*T[i].D);
  return;
 }
 total++;
 let h=x.reduce((s,a)=>s+a,0);
 let C=Math.max(0,Math.ceil((3*D-30)/2));
 if(C>h*(h-1)/2){collisionExcluded++;return}
 let U=3*(9*(13-h)+x.reduce((s,a,i)=>s+a*T[i].u,0));
 let B=x.reduce((s,a,i)=>s+a*T[i].b,0),pairs=[];
 for(let i=0;i<5;i++)for(let j=i;j<5;j++){
  let n=i===j?x[i]*(x[i]-1)/2:x[i]*x[j],gain=2*T[i].M*T[j].M;
  B+=n*gain;pairs.push({n,loss:gain-2*T[i].J*T[j].J});
 }
 pairs.sort((a,b)=>a.loss-b.loss);
 for(let p of pairs){let k=Math.min(C,p.n);C-=k;B-=k*p.loss}
 let W=U+B-8*(15-D);
 if(!(U>B&&W>0&&W*W>4*U*B))throw Error("surviving profile");
 checked++;
}
go(0,[],0);
console.log(total,collisionExcluded,checked); //190,8,182
```

The exact replay passes all 182 surviving profiles. The reverse triangle
inequality then gives R>15, hence R>=16. The lower bound's numerical
bottleneck is D9 (three class3 defect lines), 15.0288568...,
but the certificate uses exact squared comparisons only.

## 4. Explicit upper witness

Label points by the following normalized projective coordinates,
first nonzero coordinate 1, in lexicographic order:

[[0,0,1],[0,1,0],[0,1,1],[0,1,2],[1,0,0],[1,0,1],[1,0,2],[1,1,0],[1,1,1],[1,1,2],[1,2,0],[1,2,1],[1,2,2]]

The thirteen lines, in the same normal-vector order, are

[[1,4,7,10],[0,4,5,6],[3,4,9,11],[2,4,8,12],[0,1,2,3],[1,6,9,12],[1,5,8,11],[0,10,11,12],[3,6,8,10],[2,5,9,10],[0,7,8,9],[2,6,7,11],[3,5,7,12]]

Within each 4-site sorted line use pair bits 01,02,03,12,13,23
(relative to that line), least significant bit first. Red masks:

[63,63,52,0,38,63,40,0,42,38,0,4,63]

Every graph pair occurs on exactly one line. Directly counted the
collinear mono triangles: 35; noncollinear mono triangles: 21;
total mono triangles: 56 (29 red,27 blue); 39 red graph edges.
The vector of degree deviations is [-1,0,-1,1,1,1,1,0,-1,0,0,-1,0].
Thus D=17 and the squared-deviation charge=4, agreeing with R=21.
The witness was found by search, but its verification is exact.

## Archive roots

- [Projective hexagon saturation in all orders](littlewood-projective-plane-hexagon-saturation-all-orders.md):
  the incidence Gram separates linewise signals and local residuals.
- [Moore-57 projective seam load variance](moore57-projective-seam-three-resolution-load-variance.md):
  named intersections couple two variance stocks. Here singleton
  bad incidences force a minimum number of cross-term discounts.
- [Seven-color Fano tetrahedral repair atlas](erdos151-seven-color-exact-template-atlas-fano-tetrahedral-repair.md):
  extend the exact one-extra-face Fano obstruction beyond order2;
  PG(2,3) needs at least sixteen extra omissions, not just one.

This quantitative extension is different from the contemporaneous exact
affine/projective classification. Remaining task: close the repair
bracket, potentially exploit automorphism orbits of defect-line
profiles and exact degree-deviation dynamic programming.
