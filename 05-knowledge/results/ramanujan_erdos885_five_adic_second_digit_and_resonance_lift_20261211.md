# Erdős #885: the mod-five curvature resonance is a smooth lifting disk

**PROVED, common unit branch only.** Take five distinct nodes on each
axis, with each axis constant mod 5, and write R=x_0+y_0 for a square
unit in Z_5. The roots are on one common branch. Let D be the 4-by-4
anchored mixed curvature matrix as in
[Heraclitus](heraclitus_erdos885_odd_prime_curvature_resonance_20261211.md),
and V the product of the two full five-node Vandermondes. Put

    a_i=(x_i-x_0)/(5R), b_i=(y_i-y_0)/(5R)   (i=1..4),
    S=sum a_i, T=sum b_i, U=e_2(a), W=e_2(b),
    F=(2^22 R^18/175) det(D)/V.

Then F is an integral restricted power series in a,b, including the
analytic continuation at coincident nodes, and

    F = 1+7(S+T)+17 ST+15(U+W)  mod 25.                      (1)

Thus the excess above the two spatial Vandermondes is exactly
2+v_5(F). The mod-five resonance (1+S)(1+T)=3 is inherited; (1) gives
the exact next digit and a second elementary-symmetric term that a mere
lift of the two sums misses.

In fact fix b and any three a-coordinates. Whenever T≠−1 mod 5, varying
the remaining a-coordinate is a bijective isometry Z_5→Z_5 for F. In
the resonant residue class its image is exactly 5 Z_5, with a unique
lift of every additional digit. If T=−1 the resonance is impossible.
This is a local branch law for the **normalized** minor, not the full
determinant with moving Vandermondes and not the occurrence of integral
square-root grids. For independent Haar offsets on this branch, the
excess is 2 with probability 21/25, and for j>=1 it is 2+j with
probability (16/125)5^(-(j-1)). Colliding offset nodes have Haar
measure zero. The question of a real integer five-by-five grid stays open.

## Keep just four index shapes

Divide the two spatial alternants in the Taylor Cauchy–Binet expansion
by their Vandermondes. For a sorted positive index set r=(r_1,...,r_4)
the quotient in the scaled offsets is the Schur polynomial of reverse
increments (r_4−4,...,r_1−1). The sign convention here uses increasing
powers both in the numerator and in the Vandermonde. For consecutive
indices the quotient is 1. Including the factors 5R from the actual
nodes, the coefficient of a pair of those Schur polynomials is

    (-5)^(sum r + sum s - 20) det(M_rs)/det(M_00) * W_0^2/(W_r W_s),
    M_rs[i,j]=(2*r_i+2*s_j-3)!!, W_r=prod_i 2^(r_i) r_i!,

where index 0 means (1,2,3,4). The common branch root factor is
R^2 and the leading inverse powers are R^-20, giving R^-18;
det(M_00)/W_0^2=175/2^22. All R-dependence cancels from the
dimensionless coefficient ratio.

For clarity, after extracting row (2r_i−1)!!, the moment determinant
is a polynomial alternant in the 2r_i. The row Vandermonde contributes
at least v_5(1!2!3!)=0; this shows a lower bound of
sum v_5((2r_i−1)!!). Apply the same column bound and take their average
to get a symmetric lower bound. Combined with denominators and the
explicit powers of five, the excess above the leading coefficient is
at least half the increase of the combined index weights
w(r)=2r+v_5((2r−1)!!)−2v_5(r!). For r=1..7 their list is
2,4,7,9,9,11,13; for r>=8 the bound w(r)>=2r−(r−1)/2>=13
holds by the factorial estimate. The minimal four-index sum is 22.
For coefficient precision mod 25 only four shapes can occur on
either side: 1234, 1235, 1236, 1245, of weights 22,22,24,24. Both
sides cannot simultaneously have weight 24. The corresponding spatial
polynomials are 1, e_1, e_1^2−e_2, e_2. The coefficient table modulo 25 is

    1   7   0  15
    7  17   0   0
    0   0   0   0
   15   0   0   0

by the double-factorial formula just displayed, yielding (1).
The same lower bound shows that all pairs of index sets have integral
coefficients, tending 5-adically to zero, so the Schur sum is a restricted
series; no pointwise division by a nearly zero Vandermonde is hidden
in the lifting argument.

Reducing the table mod five gives 2(1+S)(1+T)−1. With b and the three
other a-coordinates fixed, the last a-coordinate has slope 2(1+T)
mod five. The difference quotient for every two input values agrees
with this unit modulo five, since the remaining restricted series has
all coefficients divisible by five. This proves isometry; it induces
a permutation at every finite level, hence is onto by completeness.
With Haar offsets T is uniform mod5; four T classes admit the one
resonant S class. The tail above resonance is geometric, giving the law.

## Archive links and exact replay

The [March S71c inversion](https://github.com/eliottcassidy2000/math/commit/b5972508ee48a462691034f18b8cace290934ded)
used Vandermonde evaluation to separate low coefficients before
interpreting them. The analogous move here is dividing off the positional
Vandermonde before trying to price coincidence. Its part that does not
transfer is any claim that low coefficient reads determine the entire
object. For the classical generalized alternants see
[Krattenthaler, Advanced Determinant Calculus, §2.1 p. 6](https://www.mat.univie.ac.at/~kratt/akkomb/detsurv.pdf#page=6);
the Schur quotient makes the second symmetric moment visible. The
branch-weight argument uses [Nemenyi's Taylor-index method](nemenyi_square_root_curvature_exact_dyadic_wronskian_20261211.md)
and Heraclitus's mod-five tied terms, not a new result on 2-adic roots.

The replay first checks the table, then compares 500 direct branch-root
determinants including 78 resonances, and checks 252 direct finite
isometry differences through four powers of five.

```js
console.log((()=>{
const I=[[1,2,3,4],[1,2,3,5],[1,2,3,6],[1,2,4,5]];
const df=n=>n<=1?1n:BigInt(n)*df(n-2), fac=n=>n<2?1n:BigInt(n)*fac(n-1);
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const sm=l=>l.reduce((a,b)=>a+b,0);
const w=l=>l.reduce((a,i)=>a*(2n**BigInt(i))*fac(i),1n);
function det(A){if(!A.length)return 1n;return A[0].reduce((s,a,i)=>s+(i%2?-1n:1n)*a*det(A.slice(1).map(row=>row.filter((_,j)=>i!==j))),0n);}
function mod(a,m){return (a%m+m)%m;}
function inv(a,b){for(let j=1n;j<b;j++)if(mod(a*j,b)===1n)return j;throw Error([a,b]);}
const mm=(X,Y)=>det(X.map(x=>Y.map(y=>df(2*x+2*y-3))));
const P=mm(I[0],I[0]),W=w(I[0]);
function c(X,Y){let k=sm(X)+sm(Y)-20;
 let a=(-5n)**BigInt(k)*mm(X,Y)*W*W,b=P*w(X)*w(Y),t=g(a,b);a/=t;b/=t;
 return mod(a*inv(b,25n),25n);}
const want=[[1,7,0,15],[7,17,0,0],[0,0,0,0],[15,0,0,0]];
if(String(I.map(i=>I.map(j=>c(i,j))))!==String(want)) throw Error("table");
function root(A,z,p,k){let q=z,M=p;for(let t=1;t<k;t++,M*=p){
  let ok=false;for(let d=0n;d<p;d++){const a=q+d*M;if((a*a-A)%(M*p)===0n){q=a;ok=true;break;}}if(!ok)throw Error("no root");
}return q;}
function van(X){return X.reduce((v,a,i)=>X.slice(0,i).reduce((z,b)=>z*(a-b),v),1n);}
function val(x){if(!x)return Infinity;let v=0;while(x%5n===0n){v++;x/=5n;}return v;}
function F(X,Y,z,M=25n){const R=z*z,Q=X.map(x=>Y.map(y=>root(R+x+y,z,5n,75)));
 const A=X.slice(1).map((_,i)=>Y.slice(1).map((_,j)=>Q[i+1][0]+Q[0][j+1]-Q[i+1][j+1]-Q[0][0]));
 const U=det(A)*W*W*R**18n,D=P*van(X)*van(Y);
 const q=g(U,D);if(D/q%5n===0n)throw Error("fraction");
 return mod(U/q*inv(mod(D/q,M),M),M);
}
const sum=X=>X.reduce((s,x)=>s+x,0n);
const e2=X=>X.reduce((s,x,i)=>s+x*sum(X.slice(0,i)),0n);
let state=12345, checks=0,res=0,iso=0;
const rnd=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state%n;};
for(let t=0;t<500;t++){
  let z=1n+BigInt(rnd(4)),R=z*z;
  const nodes=()=>[0n,...Array.from({length:4},(_,i)=>5n*BigInt(100*(i+1)+rnd(90)+1))];
  let X=nodes(),Y=nodes(),a=X.slice(1).map(x=>mod(x/5n*inv(R,25n),25n)),b=Y.slice(1).map(y=>mod(y/5n*inv(R,25n),25n)),s=sum(a),t0=sum(b);
  const exact=F(X,Y,z);
  const pred=mod(1n+7n*(s+t0)+17n*s*t0+15n*(e2(a)+e2(b)),25n);
  if(exact!==pred)throw Error([X,Y,exact,pred].join(";"));checks++;
  if(exact%5n===0n)res++;
  if((1n+t0)%5n!==0n&&t<80){
    for(const j of [1n,5n,25n,125n]){
      const X1=X.slice(); X1[4]+=5n*j;
      const n=F(X1,Y,z,625n)-F(X,Y,z,625n);if(val(n)!==val(j))throw Error("isometry");iso++;
    }
  }
}
return {checks,res,iso};
})());
```
