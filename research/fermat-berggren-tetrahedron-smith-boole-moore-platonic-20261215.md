# The marked Berggren tetrahedron beyond its Boolean shadow

A local stencil does not tell us the closure geometry. If 3 and 5 are odd weights, both act as 1 modulo two. If they are sheared Rule 90 **depths**, the supports are {0,1,2,3} and {0,1,4,5}: the same two-dimensional submask cube after readdressing one bit, not the same four lattice sites. If they are **periods**, the two cycle operators again differ. Write A=S+S^(−1) on the even-sum bit subspace. On C₃, A=I; on C₅, A²+A=I because A²+A sums all four other entries. Thus every nonzero vector of the latter subspace has period three. These are distinct meanings of the same odd weights.

## Literal parent-plus-children tetrahedron

Take the ordered primitive triple P=(x,y,z)=(m²−n²,2mn,m²+n²), m>n coprime and of opposite parity. In this convention y is the even leg. Use the [three standard Berggren matrices](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf); the Euclidean geometry of the three children is also studied in [Koszegyova, Csókási and Hirjak](https://www.ejpam.com/ejpam/article/view/5323). Set v=z−y, h=x+y−z. For standard A,B,C in the order below, the integer edge matrix with columns AP−P, BP−P, CP−P is column-equivalent by determinant-one operations to the matrix with columns
```
2(v,x+v,x+v),   2y(2,1,2),   −2x(1,2,2).
```
Indeed use AP−P, BP−AP, CP−BP, with A=[[1,-2,2],[2,-1,2],[2,-2,3]], B=[[1,2,2],[2,1,2],[2,2,3]], C=[[-1,2,2],[-2,1,2],[-2,2,3]].

**Exact Smith factors: (2, 2h, 2xy). Exact Euclidean volume: (4/3)xyh.** Divide the displayed matrix by 2. Its entry gcd is one, since it contains coprime x and y. The minors joining the last two columns have gcd xy. The cross product of the first and last columns has entries with gcd xh. The cross product of the first two has entries with gcd y·gcd(x,v): after removing y its entries are x+v, 2x, −2x−v, which generate (x,v). Hence the total minor gcd is gcd(xy,xh,y·gcd(x,v)) = gcd(y,h)gcd(x,v), because gcd(x,y)=1. Now gcd(y,h)=2n, gcd(x,v)=m−n, and h=2n(m−n). The normalized determinant is −xyh. Its Smith factors are therefore 1,h,xy (indeed xy/h=m(m+n)); restoring the scalar 2 gives the result. This proves that these are four affinely independent Euclidean vertices, not just four names. The root (3,4,5) has Smith factors (2,4,24) and volume 32. The face formed by the children is not generally equilateral, and the tetrahedron is not asserted to be regular.

**The unmarked Smith factors recover the marked arithmetic triple.** They give h and P_0=xy. From z=x+y−h and z²=x²+y²,
```
x+y = P_0/h + h/2.
```
The legs are the two roots with that sum and product; parity names the even leg, and z follows. Thus the full Smith list distinguishes every primitive parent in this convention even though their local Boolean stencil is identical.

The Boolean stencil collapses P, AP, BP and CP to the *same point* modulo two. The third child CP already separates from both AP and BP modulo four because their difference has first coordinate 2 mod 4. The closest pair is AP and BP: their difference is 2y(2,1,2) and its minimum 2-adic coordinate valuation is 1+v₂(y). Thus the least modulus 2^k that distinguishes all the **children** is k=2+v₂(y), unbounded over primitive triples. This cutoff concerns the child face, not the parent-versus-child separation.

## Fermat marks, Moore closure and literal regular maps

For the Fermat hypothesis F_j=M²+1, M=2^(2^(j−1)), j≥1, the canonical primitive triple is (M²−1,2M,M²+1). The smallest field-size rung 3 is not a positive primitive hypotenuse. On 5,17,257,65537 the child-face cutoffs are respectively **mod 16, 32, 128, 2048**. The Smith factors in this family are (2,4(M−1),4M(M²−1)). Both conclusions hold for this triple even if F_j is composite; no primality criterion is inferred. The binary phase therefore flattens a family with genuinely increasing local precision.

By contrast the Moore bound at diameter two is d²+1: the pentagon C₅ at degree two and the Petersen graph at degree three both attain it. In the [marked two-rail construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_orientation_cubic_moore_transition_20261209.md), the canonical Fermat root M of −1 mod M²+1 supplies steps 1 and M; the rail has M²+1 vertices and a spoke at every site. At M=2 the two rails give the Petersen graph on 10 vertices; as M grows the order is larger than a cubic diameter-two graph can have. A Berggren parent with three children gives four points; an interior vertex of the undirected tree has degree four. A cubic tree allows two children after arrival. The Euclidean tetrahedral witness, the cubic Moore branch and the recursive arity are not interchangeable.

The [regular-map curvature dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) is literal: (p−2)(q−2)=4 gives triangular {3,6}, square {4,4}, and hexagonal {6,3}; strict inequality gives five spherical solids. With triangular faces the regular spherical valences are 3,4,5; only 3 and 5 are odd, and {3,17} is already hyperbolic. The tetrahedron {3,3} is the self-dual spherical solid (not the cube); the square is the self-dual Euclidean tile chart. On the outer branches the octahedron/icosahedron are dual to the cube/dodecahedron. This is a finite restriction on regular flags, not on how many Fermat primes exist.

## Exact 8,156-triple check

```js
function replay(cap=200){
 const z=0n;
 function gcd(a,b){a=a<z?-a:a;b=b<z?-b:b;while(b)[a,b]=[b,a%b];return a;}
 function check(m,n){
   const x=m*m-n*n,y=2n*m*n,w=m*m+n*n,h=x+y-w;
   const A=[w-y,x+w-y,x+w-y],B=[2n*y,y,2n*y],C=[-x,-2n*x,-2n*x];
   const M=[A,B,C].map(v=>v.map(x=>2n*x));
   let d1=z,d2=z;
   for(const c of M)for(const a of c)d1=gcd(d1,a);
   for(let u=0;u<3;u++)for(let v=u+1;v<3;v++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)d2=gcd(d2,M[u][i]*M[v][j]-M[u][j]*M[v][i]);
   const [a,b,c]=M;
   const det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
   if(d1!==2n||d2/d1!==2n*h||(-det)/d2!==2n*x*y)throw [m,n];
   return [d1,d2/d1,(-det)/d2];
 }
 let N=0;for(let m=2n;m<=BigInt(cap);m++)for(let n=1n;n<m;n++)if((m+n)%2n&&gcd(m,n)===1n){check(m,n);N++;}
 return {N,fermat:[2n,4n,16n,256n].map(m=>check(m,1n).map(String))};
}
const out=replay();
if(out.N!==8156||JSON.stringify(out.fermat)!=='[["2","4","24"],["2","12","240"],["2","60","16320"],["2","1020","67107840"]]')throw out;
```
