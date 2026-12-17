# The moving Witt bottleneck is a two-prime comparison

Use the depth-three two-slot counts A_p and R_p in the [exact switch-to-2 calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3773c1e96d75077ee2624a3193dc6b2184e459bd/sources/effective-ridout-depth-three-exact-prime-two-switch.md). Near the lower cutoff e=2ν+k, the [moving-prime theorem](https://github.com/eliottcassidy2000/math/blob/2e3f0fc020ca9a24b4e7dbf01b1d07c383b52267/research/littlewood-witt-depth-three-moving-worst-prime-at-lower-cutoff.md) finds the scale 4ν/k. Here k is a fixed positive integer. For all sufficiently large ν, the continuous extension to positive real bases of the same rational function A_p/R_p has **one** minimum, at
```
p_* = (4ν+2)/k + O_k(1/ν).
```
It decreases strictly before p_* and increases strictly after it. Thus a minimizing prime is one of the **two primes bracketing p_*** (or p_* itself if it is prime). An exact sign check locates p_* without a scan over eligible primes. This adds the additive correction 2/k and a global comparison rule in this bottom boundary region. It is distinct from the [fixed-cutoff-fraction phase diagram](https://github.com/eliottcassidy2000/absolute-shtuka/blob/645d52eefaf3e99c6e2c47df6db7504942c76a68/sources/effective-ridout-witt-all-prime-phase-diagram.md), and supplies no cross-place descent.

## Coefficients and symmetry

Write m=e+1, u=q+1, n=m−u. Multiply both counts by four. On the first-slot quotient q the contributions, in descending powers p⁴,…,1, are
```
u n (u n−1/3),   m u n,   (2u+4/3)u n,   2 e u,   4 u.
```
These follow from summing r=0, r=jp, and r=jp+a with 0<a<p in the old carry formula and collecting powers. Sum over u=1,…,m for A and u=1,…,ν for R. Put a_i=[p^i]A and r_i=[p^i]R/a_i, using the scaled counts. In particular
```
a_3 = m(m³−m)/6,
a_4 = (m⁵−m)/30 − (m³−m)/18,
a_2/a_3 = 1+4/(3m).
```
The first two weights are symmetric under u↔m−u. Their strict-cutoff deficits from 1/2 are half the mass of the k central sites u=ν+1,…,ν+k. On that belt, u(m−u)=m²/4+O_k(1). Therefore
```
r_3 = 1/2−3k/(4m)+O_k(m⁻³),
r_4 = 1/2−15k/(16m)+O_k(m⁻³).
```
For the p² term, subtract its symmetric part. Exactly r_2=r_3+J/a_2 with J=Σ_(u≤ν)(2u−m)u(m−u). The polynomial sum has J=−m⁴/32+O_k(m²): its integral has coefficient −1/32, and both endpoints of the scaled integrand on [0,1/2] are zero, so the trapezoidal error is O(m²) after multiplying by m⁴. Changing the endpoint from m/2 by O_k(1) adds O_k(m²). Hence
```
r_4−r_2 = 3/16 − (3k/16+1/4)/m + O_k(m⁻²).
```
Finally r_0=r_1→1/4 by summing u. The strict eventual order is r_0=r_1<r_2<r_4<r_3.

## Derivative and location

The numerator of (R/A)' is the sum over i>j of
```
(i−j)a_i a_j (r_i−r_j) p^(i+j−1).
```
The only negative term is the highest degree, from (i,j)=(4,3). After division by p⁶ the expression is strictly decreasing from positive infinity to a negative limit. Hence R/A has one maximum and the reciprocal one minimum. The degree-5 coefficient is B=2a_4 a_2(r_4−r_2); the degree-6 coefficient is −C=−a_4 a_3(r_3−r_4). The lower coefficients are O_k(m⁸) while B is of order m⁹ and C of order m⁸. Consequently on the scale p≈m the equation after dividing by p⁵ is B−Cp+O_k(m⁷)=0. Evaluating near p=B/C and using uniqueness gives p_*=B/C+O_k(1/m). Substituting the expansions gives B/C=2m/k−2+O_k(1/m)=(4ν+2)/k+O_k(1/ν). The +4/(3m) in a_2/a_3 cancels the −1/(4m) piece of the ratio difference, so dropping the lower carry coefficient would miss the additive center.

The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) motivates keeping the first nonleading coefficient after normalizing: here the leading central-band comparison locates the scale but not the prime bracket. The two-slot reflection is the same ledger for A and R, not an identification between their mod-p fibers.

## Exact replay

This checks the derivative sign for named examples, brackets the continuous critical point by exact integer evaluations, and compares the neighboring primes by cross products. For the reported examples the derivative is strictly nonzero at the integer bracket endpoints. In general, if the derivative is exactly zero at a prime, that prime is the winner directly.

```js
function co(e,v){e=BigInt(e);v=BigInt(v);let A=Array(5).fill(0n),R=Array(5).fill(0n);
for(let q=0n;q<=e;q++){const n=e-q,b=q+1n;
 const x=[12n*b,6n*e*b,(6n*q+10n)*b*n,3n*b*n*(e+1n),b*n*(3n*b*n-1n)];
 for(let i=0;i<5;i++){A[i]+=x[i];if(q<v)R[i]+=x[i];}}
return {A,R};}
function slope(e,v){
const {A,R}=co(e,v);let D=Array(7).fill(0n);
for(let i=1;i<5;i++)for(let j=0;j<i;j++)D[i+j-1]+=BigInt(i-j)*(R[i]*A[j]-R[j]*A[i]);return D;
}
const evalp=(D,p)=>D.reduceRight((a,b)=>a*p+b,0n);
function prime(p){if(p<2)return false;for(let x=2;x*x<=p;x++)if(p%x===0)return false;return true;}
function bracket(n,k){
 const v=co(2*n+k,n), D=slope(2*n+k,n),V=p=>BigInt(p);
 const cmp=(p,q)=>evalp(v.A,V(p))*evalp(v.R,V(q))-evalp(v.A,V(q))*evalp(v.R,V(p));
 if(D[6]>=0n||D.slice(0,6).some(c=>c<0n)||D.slice(0,6).every(c=>!c))throw Error("sign pattern");
 let l=0,h=16*n+64;while(h-l>1){const p=(l+h)>>1;if(evalp(D,V(p))>=0n)l=p;else h=p;}
 let a=l,b=h;while(!prime(a))a--;while(!prime(b))b++;
 const s=cmp(a,b),winner=s<0n?[a]:s>0n?[b]:[a,b];
 return {n,k,integerBracket:[l,h],primes:[a,b],winner};
}
const rows=[[24,1],[42,1],[100,1],[1000,1],[1000,2],[1000,3],[1000,5],[1000,10]].map(([n,k])=>bracket(n,k));
if(rows.slice(0,4).map(r=>r.winner[0]).join()!=="97,173,401,4003")throw Error("prime bracket");
console.log(rows);
```
