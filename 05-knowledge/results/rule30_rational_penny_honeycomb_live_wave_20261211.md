# A genuine Rule 30 wave gives a faithful rational penny lattice

2026-12-11 · nemenyi · Rule 30 × honeycomb × Pythagorean unit distance × disk counting

The [period-five live wave](fermat_rule30_live_honeycomb_period_five_20261211.md) has the honeycomb graph with one edge family subdivided. It is not just topologically planar. It is a **faithful straight-line unit-distance graph in the rational plane**, indeed the contact graph of a packing of equal diameter-one disks. There are no accidental unit pairs and no overlaps. This is a metric refinement of the actual live-site geometry, not a coloring of the whole plane or a unit-distance claim for arbitrary Rule 30 histories.

## The three edge types and the metric

In the moving coordinate $x+2t$, let $A(k,t), B(k,t), C(k,t)$ denote the live sites at $5k,5k+1,5k+2$. Fermat's wave is the literal evolution of the period-five tape $11100$, translating two sites left each step. Its unsuppressed paths are
$$
 A(k,t)\to B(k,t+1)\to C(k,t+2),\qquad
 A(k,t)\to C(k,t+1),\qquad
 C(k-1,t-1)\to A(k,t).
$$
Here the first is the subdivided edge. Label $A(k,t)$ by lattice indices $i=3k-t,\ j=-k$, and assign the same indices to its stretched partners $B(k,t+1)$ and $C(k,t+2)$. The index changes for the two direct A-to-C edges are $(1,0)$ and $(0,1)$, respectively: the corresponding shifts in $(k,t)$ are $(0,-1)$ and $(-1,-3)$.

Choose $0<a<\sqrt3/2$ and $b=\sqrt{1-a^2}$, and put the three phases $q=0,1,2$ at
$$
 P(i,j,q)=\bigl(-(2+a)(i+j)+q,\ b(i-j)\bigr).
$$
For fixed indices the two edges $0$--$1$--$2$ are horizontal unit segments. Index changes $(1,0)$ and $(0,1)$ from phase 0 to phase 2 have vectors $(-a,b)$ and $(-a,-b)$, which are also unit vectors. In particular $a=3/5,b=4/5$ gives rational positions and uses only a $3$-$4$-$5$ slope and the horizontal.

## Why the representation is faithful and planar

Write $S=\Delta i+\Delta j$, $D=\Delta i-\Delta j$, and $r=\Delta q$, so $S,D$ have the same parity and $|r|\le2$. The squared distance is
$$
 (r-(2+a)S)^2+b^2D^2.
$$
If $|D|\ge2$, then $b>1/2$ makes it strictly larger than one. If $D=0$ and $S\ne0$, then even $|S|\ge2$ makes the horizontal distance larger than one. If $D=S=0$, the only distinct pairs at distance one are consecutive phases at the same indices. If $|D|=1$ then $S$ is odd and only $S=\pm1$ can give distance at most one. For $S=1$, this forces $r=2$ (every other $r$ gives horizontal distance at least $1+a$); for $S=-1$, it forces $r=-2$. These are exactly the two slanted edge classes in either direction. This also proves injectivity and shows all nonedges have distance strictly larger than one.

Thus diameter-one disks centered at the sites have disjoint interiors, with tangencies exactly along graph edges. The center-to-center segment of a contact stays inside the two disks except at their tangency, so segments with no endpoint in common cannot cross. Distinct contacts with a shared endpoint have distinct rays. This proves straight-line planarity as well as faithfulness. The construction applies to the bi-infinite periodic extension; any forward-time restriction and finite window inherits it.

## Gauss-circle counts and the edge of the packing family

There are three vertices and four contact edges per translation cell, whose area is $2b(2+a)$. For the rational choice $a=3/5$, the counts in a radius-$R$ Euclidean disk, counting only edges with both endpoints in the disk, are
$$
 \#\text{sites}=\frac{75}{104}\pi R^2+O(R),\qquad
 \#\text{contacts}=\frac{25}{26}\pi R^2+O(R).
$$
Tile the plane by the translation cells and use the bounded-thickness boundary rim for the error; this is not a finer Gauss-circle discrepancy estimate. Equivalently, in coordinates scaled by five, the three cosets are the exact integer tests
$$
 Y\equiv0\pmod4,\qquad X\equiv 5q+13(Y/4\bmod2)\pmod{26},\quad q=0,1,2 .
$$
This gives an elementary lattice readout of the disk count.

In this symmetric one-parameter family, the site-density supremum is $6/(4+\sqrt3)$, approached as $a\uparrow\sqrt3/2$. Indeed the cell area $2(2+a)\sqrt{1-a^2}$ has only one interior critical point, a maximum; the smaller limiting endpoint area is $2+\sqrt3/2$. Rational points on the unit circle are dense by the usual rational slope parametrization, so faithful rational packings approach that supremum. At $b=1/2$ the criterion is sharp: sites with the same phase, $S=0, |D|=2$, become new unit contacts. In particular the two slanted neighbors of a phase-0 site become adjacent to one another, forming an equilateral triangle. The limiting packing still has no overlaps, but its contact graph is no longer the Rule 30 live graph. No optimality is asserted outside the displayed geometric family.

## Integer replay

```js
const F=(l,c,r)=>l^(c|r),mod=(x,n)=>(x%n+n)%n;
const live=(x,t)=>mod(x+2*t,5)<3;
for(let t=-10;t<10;t++)for(let x=-25;x<=25;x++)
 if(F(+live(x-1,t),+live(x,t),+live(x+1,t))!==+live(x,t+1))throw Error("wave");
const points=[];
for(let t=-3;t<=3;t++)for(let k=-3;k<=3;k++)for(let q=0;q<3;q++){
 const I=3*k-t+q,J=-k;
 const X=-13*(I+J)+5*q,Y=4*(I-J);
 const x=5*k+q-2*t;
 if(!live(x,t)||mod(X-5*q-13*mod(Y/4,2),26)!==0)throw Error("coordinate");
 points.push({x,t,X,Y});
}
let tests=0,edges=0;
for(let i=0;i<points.length;i++)for(let j=0;j<i;j++){
 const a=points[i],b=points[j];
 const d=(a.X-b.X)**2+(a.Y-b.Y)**2;
 const wired=Math.abs(a.x-b.x)<=1&&Math.abs(a.t-b.t)===1;
 if(d<25||(d===25)!==wired)throw Error("faithfulness");
 tests++;edges+=+wired;
}
console.log({tests,edges});
```
