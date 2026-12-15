# The three marked residual pivot jets have no integral torsion

The [three framed projections](https://github.com/eliottcassidy2000/absolute-shtuka/blob/51dccf6cee7f90aaf3864dc644ceaecff35127b5/sources/project11-three-framed-projections-force-all-axis-factors.md) force h=[XY(X+Y)]^t R at the released source parameters. This note identifies precisely what arithmetic is, and is not, lost when replacing the residual coefficient packet R by its three marked jets. No lifting of the actual product-space membership is assumed.

## Exact integral rule

Let R be a homogeneous binary form of degree e≥0. Read the first a, b and c Taylor **coefficients** respectively of
```
R(1,y) at y=0,
R(x,1) at x=0,
R(1,u−1) at u=0.
```
All three readings use fixed affine trivializations and ordinary polynomial coefficients, not derivatives divided by a possibly nonunit factorial. Over any commutative ring, if a+b+c≤e+1 then arbitrary readings lift, and the kernel is exactly
```
              Y^a X^b (X+Y)^c · forms of degree e−a−b−c.
```
A negative degree means the zero space. If a+b+c>e+1, keep prefixes of the three jets of any lengths summing to e+1. They reconstruct the whole form uniquely; the omitted readings are explicit integer linear functions of those kept. Consequently the observation matrix over Z has precisely min(a+b+c,e+1) nonzero Smith factors, **all equal to 1**, with no exceptional residue primes. This is a concrete projective version of the unit-node confluent Vandermonde principle (compare [Krattenthaler's determinant survey](https://arxiv.org/abs/math/9902004)).

**Construction.** Insert the two endpoint packets into the first a and last b ordinary coefficients, producing a polynomial P without overlap. The difference R−P must be X^bY^a S. In the third chart this equals (u−1)^a S(1,u−1), whose multiplier has constant coefficient (−1)^a. The first c coefficients therefore determine the first c coefficients of S(1,u−1) by integral triangular division. Set the remaining coefficients of that chart to zero and substitute u=1+Y/X, homogenizing to degree e−a−b; the inequality guarantees no negative exponent is introduced. If c=0 and e−a−b<0 the endpoints already fill the entire form, so set S=0. For the kernel, the first c coefficients of S vanish in the third coordinate exactly when it is divisible by (X+Y)^c. This gives an explicit integer section whenever the read size is at most e+1 and reconstructs from any saturated subpacket. In the overloaded case the image is the graph of the omitted integer rows, proving saturation and the Smith claim. Failure of primality of the field plays no role, even in characteristic two.

## What the compulsory factor does to the reads

Divide the h-jets by the marked t-th powers of the local parameters. What remains in the first two charts multiplies the R-jet by (1+y)^t or (1+x)^t; the third multiplies by (u−1)^t. Each is a triangular *unimodular* change on any fixed truncated jet. Thus the same rank and Smith statement applies to these shifted h-jets. Their leading reads are the marked R evaluations up to signs, not separate arbitrary scales. If exact valuation is higher on an axis, that zero becomes another linear condition in its jet; one may impose it before the nonzero mark test.

The section just described has an explicit height operator: write its integer matrix J from the binomial substitution and the truncated inverse of (u−1)^a. Its exact worst-case coefficient height on a jet box of radius H is H times the largest absolute row sum of J, attained by aligning input signs for that row. This is a prime-independent transfer **conditional on a common integral jet packet**. Multiplying back by the compulsory factor costs at most an additional 2^t in coefficient height. Neither step proves such a packet can be selected from the actual capped product space. In particular, the [joint pivot-source matrix](https://github.com/eliottcassidy2000/absolute-shtuka/blob/267abc82b0e917991192c39cc3275e76890af975/sources/project11-joint-pivot-and-certificate-coefficient-system.md) must still deliver the same source-admissible packet across primes. The jet read contributes no determinant denominators to that task.

Compare [the archival Vandermonde change between figurate axes](https://github.com/eliottcassidy2000/math/blob/6bfffca287c34ddd15efe38a191df6bf80d1ec3b/03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md): shifting an origin uses an integral Pascal change of coordinates, but a truncation still changes visibility. Here the three projective anchors are essential: over Z, moving the last point to [1:−2] makes the two degree-one value reads at [1:0] and [1:−2] have determinant −2, so their image is no longer saturated. This is the geometric/arithmetic boundary of the no-torsion statement, not a proposed absolute-shtuka construction.

## Replay

The following verifies 12,000 arbitrary packets over varying moduli, including composite rings and characteristic two.
```js
let seed=9102, ran=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
const C=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let j=1;j<=k;j++)x=x*(n+1-j)/j;return x};
function rec(e,A,B,T,m){
 let a=A.length,b=B.length,c=T.length,P=Array(e+1).fill(0),mod=x=>(x%m+m)%m;
 A.forEach((x,i)=>P[i]=x); B.forEach((x,i)=>P[e-i]=x);
 const third=(P,j)=>mod(P.reduce((s,x,i)=>s+(i>=j?x*C(i,j)*(-1)**(i-j):0),0));
 const U=[];
 for(let j=0;j<c;j++){
  let r=mod(T[j]-third(P,j));
  for(let i=0;i<j;i++)if(j-i<=a)r-=U[i]*C(a,j-i)*(-1)**(a-(j-i));
  U[j]=mod((-1)**a*r);
 }
 for(let i=0;i<c;i++)for(let j=0;j<=i;j++)P[a+j]=mod(P[a+j]+U[i]*C(i,j));
 if(A.some((x,i)=>P[i]!==x)||B.some((x,i)=>P[e-i]!==x)||T.some((x,j)=>third(P,j)!==x))throw Error("interpolation");
 return P;
}
for(let i=0;i<12000;i++){
 const e=ran(13),a=ran(e+2),b=ran(e+2-a),c=ran(e+2-a-b),m=2+ran(79);
 const v=n=>Array.from({length:n},()=>ran(m));
 rec(e,v(a),v(b),v(c),m);
}
console.log("12,000 arbitrary triple packets reconstructed, including characteristic 2 and composite moduli.");
```
