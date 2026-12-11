# Shallow dyadic Smith invariants and a three-minor resonance in #885

**Proved for the common odd branch.** If each axis is constant modulo
eight, the full *unstripped* 4-by-4 Newton curvature block on the
normalized coordinates has Smith valuations **(2,3,5,8)**. This holds
at the shallow depth, not just in confluent boxes. Meanwhile an actual
3-by-3 curvature minor can gain a bit: the first normalized digit
vanishes exactly when one of two selected offset sums is odd.

Write X_i=(x_i−x_0)/4, Y_j=(y_j−y_0)/4, with X_0=Y_0=0 and all
X_i,Y_j even. The root is the common analytic odd branch on
R+4(X+Y), R=x_0+y_0 odd. The anchored matrix D has entries
root(X_i,Y_j)−root(X_i,0)−root(0,Y_j)+root(0,0); reversing that
convention has no effect on the conclusions. Define the integral
Newton block N_ij by taking divided differences of orders i,j on
the prefixes X_0,...,X_i and Y_0,...,Y_j, for 1≤i,j≤4, **without**
removing digit powers. Compare
[Kaczynski's deep stripped-matrix result](kaczynski_erdos885_dyadic_laguerre_smith_20261211.md)
and [Nemenyi's shallow full-determinant result](https://github.com/eliottcassidy2000/math/commit/c411ee8a9bce5bfbfe66df44e5d0aa995cc1b466).
The unstripped exponents do not follow simply by adding digit powers
to the stripped list. A [parallel shallow stripped calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797011148590119) gives (0,1,3,4); the diagonal stripping is not unimodular.

## The determinantal ideals

As in those proofs, the Taylor coefficient matrix on positive orders
r,s is diagonally unit-equivalent to

    c_rs = 2^(popcount(r)+popcount(s)) M_rs,
    M_rs = (2r+2s−3)!!.

Every l-minor of M is divisible by 2^B_l, with
B_l=l(l−1)/2+sum_(a=1)^(l−1) v_2(a!). To see this, strip the odd factor
(2r−1)!! from a row of index r. Each remaining column is a monic
integer polynomial in 2r. The row Vandermonde divides the alternating
determinant and is itself divisible by 2^B_l: in the unscaled integer
indices the factorial product divides the Vandermonde by the integral
binomial basis. For row and column sets both consecutive 1,...,l,
all these factors are exact.

The Newton transform of X^r at order i is zero for r<i, one for r=i,
and a complete symmetric polynomial of degree r−i in the selected
nodes otherwise. When r>i it is divisible by at least 2^(r−i); likewise
on Y. In a Cauchy–Binet term for a minor on increasing Newton orders
I,J, coefficient row orders r and column orders s must have r_j≥I_j,
s_j≥J_j. If, for instance, r_j<I_j, the first j monomial columns
are all zero in the last l−j+1 rows of the row transform.

Every surviving term thus has valuation at least B_l+2l. This bound
is exact for l=1,2,3 by choosing I=J equal respectively to (1), (1,2),
and (1,2,4). These selected indices have digit weight one, and equality
in the term bound forces the coefficient orders to be exactly the
chosen ones; an order increase charges at least one additional bit.
The corresponding moment minors have valuations 0,1,4. For the
last one the integer determinant is 347760. Thus the first three
determinantal valuations are 2,5,10.

For the full block, its determinant is the anchored determinant
divided by the two normalized spatial Vandermondes. The two weight
lists in the anchored expansion use r+popcount(r); the four smallest
indices as a group are exactly (1,2,3,4). All other terms are higher.
The leading order is B_4+2(1+1+2+1)=18, recovering Nemenyi's result
for the determinant and completing the Smith list by successive
differences. In particular the third pivot is seen by a skipped
Newton order, not by taking the first three orders.

## An exact bit on the actual three-minors

Choose any three non-anchor X nodes and three non-anchor Y nodes,
with index sets I,J. Let V_X(I), V_Y(J) be their Vandermondes
*including the corresponding zero anchor*. Then

    det D[I,J] / (2^12 V_X(I) V_Y(J))
      ≡ (1+sum_(i in I) X_i/2)(1+sum_(j in J) Y_j/2)  (mod 2).

The quotient is integral over Z_2. To prove this, use the actual
monomial evaluation minors instead of Newton coefficients. Divide
each by its anchor-inclusive spatial Vandermonde. The quotient is
homogeneous of degree sum r_i−6 (factor one X from each row, then
use the ordinary alternant). The least combined index weight
is tied only by (1,2,3) and (1,2,4); order four costs one extra
spatial factor but has one less digit factor. The spatial quotient
is 1 for the first triple and the sum of the selected nodes for the
second (the first elementary symmetric polynomial). All four
moment minors from those two choices have valuation four, so their
unit parts are odd; all other terms are higher. This gives the
product of the two parity reads.

For example if all four non-anchor nodes of an axis are 8 mod 16
from the anchor, every actual three-minor gains at least one bit
above its individual Vandermonde charge. This is a condition on
literal minors, even though the Newton block's whole Smith list
is stable and the full determinant does not gain a bit. It is a
local result on the common odd branch, not a general square-grid
exclusion.

## Replay

Lift the literal roots modulo 2^192, evaluate both-divided-difference
blocks, and check the Smith list on 1,000 grids. A second calculation
uses the literal anchored curvature minors: 16,000 first digits,
including 2,384 vanishing normalized digits.

```js
function dfact(n){let x=1n;for(let i=1;i<=n;i+=2)x*=BigInt(i);return x}
function p2(n){let z=0;for(;n;n&=n-1)z++;return z}
function vp(n){if(!n)return 1e9;let z=0;while(n%2n===0n){n/=2n;z++}return z}
function smith(M){
 let n=M.length,S=[],bits=8*n*n+32,P=1n<<BigInt(bits);
 let A=M.map(row=>row.map(x=>(x%P+P)%P));
 function inv(a){let x=1n;for(let j=1;j<bits;j*=2)x=(x*(2n-a*x))%P;return (x+P)%P}
 for(let j=0;j<n;j++){
  let u=j,v=j,best=1e9;
  for(let i=j;i<n;i++)for(let l=j;l<n;l++){let w=vp(A[i][l]);if(w<best){best=w;u=i;v=l}}
  if(best===1e9)throw Error("insufficient precision");
  [A[j],A[u]]=[A[u],A[j]];
  for(const row of A)[row[j],row[v]]=[row[v],row[j]];
  const d=1n<<BigInt(best),I=inv(A[j][j]/d);
  for(let i=j+1;i<n;i++){let t=A[i][j]/d*I%P;for(let l=j+1;l<n;l++)A[i][l]=(A[i][l]-t*A[j][l]+P*P)%P}
  S.push(best)
 }
 return S;
}
const make=k=>Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>dfact(2*(i+j)+1)<<BigInt(p2(i+1)+p2(j+1))));

const P=1n<<192n,mod=z=>(z%P+P)%P;
function root(x){
 let a=1n;for(let b=3n;b<=192n;b++)if(((a*a-x)>>b)&1n)a+=1n<<(b-1n);return a;
}
function div(z,d){
 const u=1n<<BigInt(vp(d));if(z%u)throw Error("division");
 d/=u;let a=1n;for(let i=1;i<192;i*=2)a=mod(a*(2n-a*d));
 return mod((z/u)*a);
}
function newton(y,t){
 let x=y.slice(),out=[x[0]];
 for(let j=1;j<t.length;j++){x=x.slice(1).map((w,i)=>div(w-x[i],t[i+j]-t[i]));out.push(x[0])}
 return out;
}
const d3=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
function vand(v){let r=1n;for(let i=0;i<v.length;i++)for(let j=0;j<i;j++)r*=v[i]-v[j];return r}
let seed=153426,checks=0,digits=0,stable=0,resonant=0;
function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n}
for(let L=1;L<=5;L++)for(let j=0;j<200;j++){
 function gen(){let a=[0n];for(let i=0;i<4;i++)a.push(a.at(-1)+((1n+BigInt(rnd(40)))<<BigInt(L)));return a}
 const X=gen(),Y=gen(),R=BigInt(2*rnd(30)+1)**2n;
 const Q=X.map(x=>Y.map(y=>root(R+4n*(x+y))));
 const A=Q.map(row=>newton(row,Y)),B=Array.from({length:5},(_,i)=>newton(A.map(row=>row[i]),X));
 if(smith(B.slice(1).map(row=>row.slice(1))).join()!=="2,3,5,8")throw Error("Smith");
 checks++;
 for(let i=1;i<=4;i++)for(let l=1;l<=4;l++){
  const I=[1,2,3,4].filter(x=>x!==i),J=[1,2,3,4].filter(x=>x!==l);
  const C=I.map(x=>J.map(y=>Q[x][y]-Q[x][0]-Q[0][y]+Q[0][0]));
  const b=12+vp(vand([0n,...I.map(i=>X[i])]))+vp(vand([0n,...J.map(i=>Y[i])]));
  const alpha=I.reduce((s,i)=>s+X[i]/2n,0n),beta=J.reduce((s,i)=>s+Y[i]/2n,0n);
  const e=(1n+alpha)*(1n+beta)&1n,v=vp(d3(C));
  if(v<b||((v===b)!==Boolean(e)))throw Error("minor digit");
  digits++;if(e)stable++;else resonant++;
 }
}
console.log({checks,digits,stable,resonant});

```
