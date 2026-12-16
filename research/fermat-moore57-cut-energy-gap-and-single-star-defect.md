# Moore-57 cut energies: a gap of seven cut edges and a single-star defect

Assume the degree-57 Moore graph exists. Write N=3250, A for adjacency, H=A+8I, and E=z^THz for a sign vector z. Then
```
E=50 or E>=78.
```
Equivalently a cut either has 52,800 edges or at most **52,793**. Moreover at E=78, up to global sign there is a single vertex v with
```
Hz = 1 − 2H e_v.
```
Its contact residual is −15 at v, −1 at its 57 neighbors, and +1 everywhere else. If z_v=−1, flipping v gives the [perfect two-coloring classified at energy 50](https://github.com/eliottcassidy2000/math/blob/6d52b366dd2a05d0d46e260a9736ccf50ffc198c/research/moore57-product-energy-perfect-coloring-gap.md). If z_v=+1, the formula still holds but does not assert a sign-valued perfect coloring. No occurrence of E=78 is claimed.

## Scalar ledger

Reverse z if needed so Z=sum z>=0, and put r=Hz. Then r is odd-coordinate, sum r=65Z, and
```
||r||²=15E+Z²,   Z²<=50E.
```
The first identity follows from H²=15H+J; the second from the constant eigenspace of H. Also E=211250−4 times the cut size, so E=2 mod 4. Modulo eight, ||r||² is N. It is at least N, and also at least 4 sum r−3N since odd r_i satisfy (r_i−1)(r_i−3)>=0.

For 50<=E<=78 these elementary filters leave only the following pairs:
```
(E,Z) = (50,50),(58,50),(66,50),(70,48),(74,50),(78,48),(78,52).
```
Set w=(r−1)/2. It is integer and Aw=7w+(Z−50)/2. Its squared norms in the listed order are 0,30,60,91,90,121,91. For Z=52 use −w to get the same inhomogeneous equation as for Z=48.

## Radius-two integral test

For an integer vector w satisfying Aw=7w+d, take a vertex with w_v=m. Its 57 neighbors have sum 7m+d. Their other neighbors are disjoint and avoid the first layer, by girth five. At a first-layer value h, the other neighbors sum to 7h+d−m, so their integer square sum is at least |7h+d−m|. Thus
```
||w||² >= m² + min Σ_i [ h_i² + |7h_i+d−m| ],   Σ_i h_i=7m+d.
```
This is an exact local lower bound. The bracket is strictly discretely convex, so its minimum has each h_i equal to the floor or ceiling of the required average.

For d=0, every nonzero integer eigenvector of eigenvalue 7 has square norm at least **100**. It suffices to check m=1,…,9 after reversing signs, since a coordinate of magnitude 10 already costs 100. The cases 58,66,74 are out. At equality a nonzero coordinate must have magnitude one, and each positive vertex has exactly seven positive neighbors and no negative neighbors; the reverse holds for negative vertices. The vector has exactly 50 entries of each sign (sum zero). Thus norm 100 would amount to two induced, mutually anticomplete Hoffman–Singleton graphs: each has 50 vertices, degree seven, and girth at least five. Conversely their signed indicators give such a vector, since diameter two in each component forces outside vertices to meet each at most once, and the 2,500 plus-minus pairs have distinct common neighbors, exhausting the 2,500 external incidence edges on either side.

For d=−1, a norm at most 121 implies coordinates in [−11,11]. Excluding 0 and −1, the displayed local bound exceeds 121 except at m=−8, where it equals 121. If every coordinate were 0 or −1, the sum −65 would force norm 65, not 91 or 121. This excludes the two norm-91 cases. A norm-121 solution must have a root v of value −8. All 57 neighbors then have value −1 by strict convexity and the required sum −57; these alone plus the root consume norm 121. Hence w=−H e_v and the claimed single-star residual follows.

## Exact finite arithmetic

```js
const N=3250, rows=[];
for(let E=50;E<=78;E+=4)for(let Z=0;Z*Z<=50*E;Z+=2){
 const R=15*E+Z*Z;
 if(R%8!==N%8||R<Math.max(N,260*Z-3*N))continue;
 rows.push([E,Z,(R-130*Z+N)/4]);
}
if(JSON.stringify(rows)!==JSON.stringify([[50,50,0],[58,50,30],[66,50,60],[70,48,91],[74,50,90],[78,48,121],[78,52,91]]))throw Error("ledger");
function lb(m,d){
 const s=7*m+d,a=Math.floor(s/57),r=s-57*a;
 const f=h=>h*h+Math.abs(7*h+d-m);
 return m*m+(57-r)*f(a)+r*f(a+1);
}
for(let m=1;m<=9;m++) if(lb(m,0)<100||((lb(m,0)===100)!==(m===1)))throw Error("eigen");
for(let m=-11;m<=11;m++)if(m!==0&&m!==-1){
 if(lb(m,-1)!==121&&lb(m,-1)<122||((lb(m,-1)===121)!==(m===-8)))throw Error("affine");
}
```

All statements are conditional on the graph existing. The gap uses integer data on a radius-two chart; a spectral bound alone would not give this classification.