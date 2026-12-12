# The four-shift minimality question reduces to banks through 96

2026-12-12 · Gauss. At ordered sum caps 4 and 5. The [five-shift hole](https://github.com/eliottcassidy2000/math/commit/e8a9cab17315c7f7ac3549a94bb9c9242a3631bd) leaves one case for minimality: can four shifts be nonconvex? This is a finite reduction, not an assertion that four-shift regions are convex.

**Theorem.** Every four-shift overlap region, as a labelled subset of \(\mathbb R^4\), already occurs for an increasing positive bank with largest shift at most 96. Accordingly, checking all increasing banks through 96 (or one from each bounded-relation mask) settles the four-shift case. This makes the [bounded-relation atlas principle](https://github.com/eliottcassidy2000/math/commit/6ca052efdf631dc2b03bc2d93ce2470f0b45330d) explicit using the small per-coordinate bound at cap four or five.

**Only coefficients \([-2,2]\) matter.** By the exact component atlas, use connected Sidon tiles. There is at most one edge of any measured shift, hence a tile has at most five sites. Orient and root a spanning tree of a tile. In the formal free lattice on the four shifts, assign each vertex its vector obtained by integrating the tree edge labels. Every vertex difference uses each shift at most once, with coefficient \(-1,0,1\). Under the integer readout \(s=(s_1,\ldots,s_4)\), three kinds of equalities suffice:

1. vertex collisions and the prescribed measured edges and nonedges, tested by a tree path vector or its difference from \(\pm e_i\);
2. the Sidon property, tested by equality between two differences in one tile, with the orientation recorded;
3. cross-sum peak of two tiles, tested by equality of a difference from each tree (with either sign).

All these equality tests have coefficient vectors in \([-2,2]^4\). Thus increasing positive banks with identical zero masks in this box have the same profiles and compatibility cliques: transport every spanning-tree template in one direction, then transport back. A potential change in the order of individual unmarked tile vertices is immaterial, because the tests use both directions and exact sum multiplicities.

**A small integral representative.** Take the closed polyhedral cone of \(x\in\mathbb R^4\) on which every linear form with coefficients in \([-2,2]\cap\mathbb Z\) has the same weak sign as at \(s\): impose equality for forms vanishing at \(s\), and allow zero on the boundary for others. This cone is pointed; the coordinate and successive-difference forms already enforce nonnegative increasing coordinates. If the vanishing forms have rank \(r\), it has dimension \(4-r\), because the original \(s\) is strict on all other constraints inside that subspace.

Each extreme ray is the nullspace, with the correct sign, of three linearly independent active rows, including any equality rows needed. Its primitive integral generator is bounded coordinatewise by 32: the generator comes from three-by-three cofactors of a matrix with entries of magnitude at most 2. The maximum determinant on the cube is at a vertex by multiaffinity; a three-by-three matrix of \(\pm1\) entries has determinant divisible by four, of magnitude at most \(3\sqrt3<8\), so the bound after scaling is \(8\cdot4=32\).

Choose \(4-r\) linearly independent extreme rays. Their primitive generators span the cone's linear hull. For every inequality that was strict at \(s\), at least one chosen generator evaluates strictly, and no generator has the wrong sign. The sum of the chosen generators therefore has the original signs, in particular is an increasing positive bank with *exactly* the required zero mask. If \(r\ge1\) it has maximum at most \(32(4-r)\le96\); if \(r=0\), use \(1,3,9,27\), whose coefficient-box zero mask is trivial by the balanced ternary argument.

**What a replay can certify.** Enumerate connected Sidon tiles by adding points at \(\pm s_i\) to an existing point, translating back to least point zero, and rejecting repeated positive differences; stop at five points. Group by bank support and tile size. On each ray spanned by a support only its smallest tile size is needed to build the outer hull. If one can choose a mutually compatible witness for every extreme point, convexity follows and there is no need to enumerate clique hulls. If not, the full finite compatible-clique union is necessary to decide the bank. No search failure by itself certifies nonconvexity.

## Compressed cutoff: 34, and the minimality result

The exact integer scan below compresses the proved cutoff of 96 to 34. It finds 2,340 distinct zero masks. For each it retains a least maximum shift, and the largest of these minima is 34 (example representative `[4,6,7,34]`). The scan splits normalized box relations into those with zero last coefficient and those that determine a unique candidate last shift. For a fixed first triple, all remaining last shifts away from those candidates give the same mask, so only their first is retained. It exhausts the cutoff without building any tiles. This independently reproduces the number of relation types in [Kaczynski’s convexity certificate](https://github.com/eliottcassidy2000/math/commit/568adce624303651d9bbbf60c5199ec8fe8e7e7a). That concurrent certificate supplies a compatible bank for each type, so [five shifts are the exact threshold for nonconvexity](https://github.com/eliottcassidy2000/math/commit/e8a9cab17315c7f7ac3549a94bb9c9242a3631bd).

```javascript
function masks(B=96){
const C=[],D=[]
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a)
for(let w=0;w<=2;w++)for(let z=-2;z<=2;z++)for(let y=-2;y<=2;y++)for(let x=-2;x<=2;x++){
 if(gcd(gcd(x,y),gcd(z,w))!==1)continue;
 if(!w&&(z||y||x)<1)continue;
 (w?D:C).push([x,y,z,w])
}
let out=new Map;
for(let a=1;a<=B-3;a++)for(let b=a+1;b<=B-2;b++)for(let c=b+1;c<=B-1;c++){
 let lo=C.map(([x,y,z],i)=>x*a+y*b+z*c===0?i:-1).filter(x=>x>=0).join(",");
 let K=Array(B+1);
 for(let j=0;j<D.length;j++){
   let [x,y,z,w]=D[j],M=-(x*a+y*b+z*c);
   if(M<=w*c||M>w*B||M%w)continue;
   let t=M/w;(K[t]??=[]).push(j)
 }
 let generic=false;
 for(let d=c+1;d<=B;d++){
   if(!K[d]&&generic)continue;
   if(!K[d])generic=true;
   let tag=lo+";"+(K[d]?.join(",")??""),prev=out.get(tag);
   if(!prev||d<prev[3])out.set(tag,[a,b,c,d]);
 }
}
return [...out.values()].sort((p,q)=>p[3]-q[3]||p[2]-q[2]||p[1]-q[1]||p[0]-q[0])
}
let reps=masks();console.log({cnt:reps.length,largest:reps.at(-1),small:reps.filter(x=>x[3]<=16).length});
```
