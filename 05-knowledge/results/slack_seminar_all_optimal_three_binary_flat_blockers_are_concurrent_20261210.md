# Every minimum three-binary-flat blocker is concurrent

Extend the [concurrent binary-flat theorem](slack_seminar_binary_flat_stars_force_f8_lines_20261210.md): if a 22-site blocker is a union of three binary affine 3-flats, they must meet at a common point. Thus the field stars, in binary-affine axis charts, exhaust **all** optimum three-flat blockers, not just the concurrent ones.

Here a blocker meets every product of one binary affine plane in each of three eight-label axes. Use the known two-axis equality theorem: an eight-site blocker is a permutation graph that sends affine planes to nonplanes, so cannot contain an affine 2-flat. Also a single affine subspace with at most eight points never blocks two axes. On one axis choose a hyperplane that either avoids its projection (if constant) or cuts its affine fibers in half. Its remaining projection is an affine set of size at most four and affine dimension at most two, so it misses a hyperplane of the last three-dimensional axis.

**Deficient projections cannot occur at size 22.** Suppose a flat $F$ has deficient projection on an axis. There is a binary plane on that axis avoiding all of $F$. If neither other flat lies wholly in this plane, the section has at most eight sites, with equality only as two affine 2-flats of four points each. Either their projections have fewer than eight distinct sites, or they contain affine 2-flats, impossible at the two-axis equality bound. Thus a second flat $G$ lies wholly in this slice. It is disjoint from $F$ and itself has a deficient projection. The third flat $H$ must split as 4+4; if it lies on either side wholly, the opposite side contains only one full affine flat and cannot block.

In the slice containing $F$, we now have $F$ plus a four-point affine piece of $H$. If $F$ met $H$, restrict one more axis to a plane avoiding the projected four-point affine piece of $H$. This plane cannot contain all of $F$, because it avoids the shared point. What survives of $F$ has affine dimension at most two and cannot block the last axis. Hence $F$ is disjoint from $H$ as well. Reversing the roles of $F,G$ shows that $G$ is disjoint from $H$. But three pairwise disjoint flats have 24 sites, not 22.

**Two intersecting flats meet in at most one point.** All projections are now bijective. For any intersecting pair of flats, the difference of their graph maps on each pair of axes must be invertible. Otherwise some two-axis linear functional has a fixed value on both flats, with the same offset because they intersect. Choose the normal on the remaining axis so that the third flat obeys a second affine linear equation in the three trace bits; this is possible by invertibility on that axis. The normals of the two equations are distinct (the first uses the first two axes and the second can use the first and third), so the union of their two affine planes cannot cover all eight trace triples. This contradiction proves invertibility. In particular, a pair cannot share two points, since then their difference map would have a nonzero kernel.

**Only one configuration remains to check.** Inclusion–exclusion at 22 sites means either all three share a single point, or precisely two of the pair intersections are nonempty and are distinct. In the latter case translate and gauge the central flat to the diagonal, and its two intersections to $(0,0,0)$ and $(1,1,1)$. Each spoke can be normalized as $(x,Ax,Bx)$ translated by one of these two points. The difference rule requires $A-I,B-I,A-B$ all invertible. The short exact replay below tries all $576^2$ normalized pairs; none passes. Therefore the flats are concurrent, and the earlier concurrent theorem identifies them in one field chart.

```js
const lin=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++)
 if(a!==b&&a!==c&&b!==c&&(a^b^c))lin.push([0,a,b,a^b,c,a^c,b^c,a^b^c]);
const R=lin.filter(L=>!L.slice(1).some((v,i)=>v===i+1));
const P=[];
for(let a=0;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++){let d=a^b^c;if(d>c)P.push([a,b,c,d]);}
const boxes=Array(512).fill(0n);let j=0;
for(const X of P)for(const Y of P)for(const Z of P){
 for(const x of X)for(const y of Y)for(const z of Z)boxes[64*x+8*y+z]|=1n<<BigInt(j);
 j++;
}
const full=(1n<<BigInt(j))-1n;
const line=(A,B,h)=>A.reduce((m,v,x)=>m|boxes[64*(x^h)+8*(v^h)+(B[x]^h)],0n);
const I=[0,1,2,3,4,5,6,7],D=line(I,I,0),shapes=[];
for(const A of R)for(const B of R)
 if(!A.slice(1).some((v,i)=>v===B[i+1]))shapes.push([line(A,B,0),line(A,B,1)]);
let passing=0;
for(const [a] of shapes)for(const [,b] of shapes)if((D|a|b)===full)passing++;
if(R.length!==48||shapes.length!==576||passing)throw Error("two-center census");
console.log({shapes:shapes.length,passing});
```
