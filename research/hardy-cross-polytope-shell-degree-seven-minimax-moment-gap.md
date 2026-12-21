# Exact degree-seven monomial deficit on the 40-contact shell

On the normalized fixture of [Riemann's degree-four rigidity theorem](https://github.com/eliottcassidy2000/math/blob/02bf1414fa18573c03e542b438b752926020f20d/research/riemann-cross-polytope-tangent-fixture-unique-design-weights.md), assign any nonnegative weights summing to one. Measure the largest absolute error among the individual coordinate monomials of total degree at most seven against the uniform sphere S³. The exact minimum is **1/208**, identical already at degree six. Every optimizer has masses (1,11,1)/13 on the axes A, signed pairs B, and one half-sign class C; uniform weights within these classes attain the bound. This continues [Erdős's sharp quartic stability](https://github.com/eliottcassidy2000/math/blob/0a269c9509884cf65624ceea0d3ffe407285b6da/research/erdos-cross-polytope-fourth-moment-sharp-stability.md) at the first degree where even the optimal weighted shell has a positive floor.

## A three-observable dual certificate

Write a,b,c for the class masses and take half-sign product +1 (reflection gives the same answer). Let T be 192 times the worst error. Three lower bounds on T are
```
U = 12c                 product x1*x2*x3*x4
V = 24a-12c             average of the four x_i^4, shell minus sphere
W = 3+9c-36a            average of the four x_i^6, sphere minus shell.
```
The averages are constants within each class and therefore require no assumption about the weights. The identity 3U+6V+4W=12 gives T≥12/13, hence the floor 1/208. Equality forces all three errors to saturate, giving a=c=1/13. A reflection only changes the sign of the first witness.

For uniform weights within classes, all odd-total moments vanish by antipodality. With all exponents even, the other nonconstant possibilities through degree six are x_i², x_i² x_j², x_i⁴ x_j², and x_i² x_j² x_k² with distinct indices when shown. Their scaled signed errors at (a,b,c)=(1,11,1)/13 are respectively 0, −4/13, 8/13, −10/13. A mixed monomial with some but not all exponents odd has zero moment by the even sign-flip symmetry. The only fully odd type besides the quartic product is x_i³ times the other three coordinates, with scaled absolute error 3/13. The error floor is attained.

The optimal weights are not unique. The optimizer set has affine dimension **31**. Equality of the pure fourth- and sixth-moment averages forces each of their eight individual errors to saturate. Given c=1/13, those eight equations fix the four axis-pair masses and the four total masses of signed-pair directions incident to each coordinate: for coordinate i, their coefficients in the pure moments are (1,1/4) and (1,1/8), respectively, so the two rows are independent. The axis constraints have rank four, and the four unsigned vertex-to-edge incidence rows of K4 have rank four over the reals: a dependency would obey u_i+u_j=0 on every edge and is zero on a triangle. The C mass constraint adds one independent row. The normalizing equation follows from those nine constraints. At the uniform-by-class optimizer, all other monomial inequalities are strict and all 40 weights positive. Hence a relative neighborhood in that 31-dimensional affine space consists of optimizers.

This is a coordinate-monomial norm on one fixture, not a bound over all spherical designs or over all functions of unit L² norm. [Weil's reflected completion](https://github.com/eliottcassidy2000/math/blob/7b5370be5d524171fa88cdcfa1bd220762e4b29a/research/weil-paper-digest-sierpinski-seams-moore-and-observers.md) adds the excluded eight directions and does achieve degree seven exactly; it is not a legal enlargement as an ℓ₁ packing.

## Integer replay of all 330 monomials

The code scales every moment to denominator 2496 at the optimal symmetric weights.

```js
const den=2496, oddDF=k=>{let w=1;for(let i=1;i<=k;i+=2)w*=i;return w;};
let peak=0,n=0,ats=[];
for(let i=0;i<=7;i++)for(let j=0;j<=7-i;j++)
for(let k=0;k<=7-i-j;k++)for(let l=0;l<=7-i-j-k;l++){
 const e=[i,j,k,l], t=i+j+k+l, r=e.filter(x=>x).length;
 const odd=e.filter(x=>x&1).length;
 let truth=0,A=0,B=0,C=0;
 if(!odd){
  truth=den*e.reduce((v,x)=>v*oddDF(x-1),1)/
    e.reduce((v,_,k)=>k<t/2?v*(4+2*k):v,1);
  A=t===0?192:r===1?48:0;
  B=(r===0?192:r===1?96:r===2?32:0)/2**(t/2);
 }
 if(!odd||odd===4) C=192/2**t;
 const delta=A+11*B+C-truth;
 if(!Number.isInteger(delta))throw Error('scale');
 if(Math.abs(delta)>peak){peak=Math.abs(delta);ats=[];}
 if(Math.abs(delta)===peak)ats.push(e);
 n++;
}
if(n!==330||peak!==12||ats.length!==9)throw Error('moment census');

```
