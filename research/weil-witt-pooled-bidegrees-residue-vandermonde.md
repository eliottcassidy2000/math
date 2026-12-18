# A common slot-weight residue gives an exact pooled Witt count

In the first-two-digit regime, arbitrary permitted bidegrees **in one residue class of the first slot weight modulo p** can be pooled exactly, even with unequal sector thicknesses and binding named slot ceilings. The answer involves a union of monomial labels and a Vandermonde rank, not the sum of the fixed-bidegree dimensions. Pooling different residues by the same rule fails.

## Statement

Let p be odd and use original variables x,y,J,K of weights 1,1,p,p. The three ideals are
```
(x^a,J), (y^b,K), ((x+y)^c,J+K−C_p(x,y)),
C_p(x,y)=((x+y)^p−x^p−y^p)/p,     1≤a,b,c≤p.
```
C_p is formed integrally before reduction. These are the two-digit ideal gates in the [source crosswalk](https://github.com/eliottcassidy2000/math/blob/2b856e5ae384295e83a3492d656365d76772612e/research/witt-carry-loss-all-three-unequal-head-thicknesses.md). At depth three our result is on the first-two-digit subring; it is the full original carrier when the permitted slot weights exclude the second tail, provided the sector conditions restrict to the stated ideals.

Fix total weight D and an arbitrary permitted set N of first-slot weights, all congruent modulo p. Discard n<a or D−n<b; those bidegrees have no opposed-sector survivors. Set A_n=floor(n/p), B_n=floor((D−n)/p). For each total tail count k let
```
S_k = { i mod p : for some n in N, 0≤i≤A_n and 0≤k−i≤B_n }.
```
Then the exact simultaneous dimension is
```
sum_{n in N} (A_n+1)(B_n+1) − sum_{k≥0} min(c, |S_k|).
```
Intersecting N with the interval from the two slot ceilings costs nothing extra. The carry-free rank instead counts the nonempty S_k. For one bidegree the formula recovers the [fixed-slot thick-diagonal dimension](https://github.com/eliottcassidy2000/abstract-structures/blob/fc16ea344fdca456e12656f103ae85154caeb246/abstract-concepts/witt-thick-diagonal-exact-fixed-bidegree-first-tail.md); for a truly pooled bank it can give a different answer from the sum of all separate nullities.

## Proof

In an opposed-sector survivor, the entire admissible bidegree passes: there is an admitted first-tail factor, or the head power alone already meets the thickness. Normalize each row as x^n y^(D−n) P_n(Z,W), where Z=J/x^p and W=K/y^p and P_n has degree bounds A_n,B_n. This is notation for ordinary polynomials before restricting. In the shear quotient set u=(x+y)/y, then invert y; this loses no kernel since the quotient is polynomial in y and K over a truncated u-chart before localization in the dimensional coordinate x+y. Now (x/y)^p=(u−1)^p=−1 modulo u^c, even for c=p. Hence x^n y^(D−n) differs from a common unit only by a sign when n runs over one residue class. Absorb that sign in the coefficients. The transformed tail satisfies Z=W−C(u), where C=(u^p−(u−1)^p−1)/p and C'(0)=−1. Replacing u by t=−C(u) is a triangular isomorphism of truncated rings.

Thus truncate the common image of Z^i W^(k−i) at (W+t)^i W^(k−i). Different k occupy disjoint homogeneous degrees in (W,t). The coefficient vector in tail degree k has entries binom(i,j) for 0≤j<c (with terms beyond k understood as zero). These depend only on i modulo p, since j<p. Any l≤c distinct residues have an invertible l by l minor in rows 0,…,l−1: binom(i,j) has leading coefficient 1/j! as a polynomial of degree j. If k<c the number of residues is at most k+1, so those rows still exist. This proves the rank formula, including repeated bidegree representations, exponent aliases, and carry jets. When c=1 only the j=0 row is kept, exactly as in the carry-free chart at every c.

## Checks and limit

- p=5, D=20, (a,b,c)=(3,3,3), N={5,10,15}: the domain has dimension 25 and the five tail groups have sizes (1,2,3,4,3). Joint rank 12 leaves **13** directions. Each of the three individual bidegrees has **zero** simultaneous survivors. Thus all 13 rely on pooled cancellation. Twelve are exact duplicate normalized rows, and one more uses the missing fourth jet. The carry-free rank is 5, not 12.
- Mixed-residue warning: p=5, D=10, (a,b,c)=(3,3,2), N={4,5,6} gives 8 domain directions and actual rank **5**, rather than the rank **4** obtained by forcing one common normalization. Literal signs cannot normalize the different u-dependent units.
- Archive links: the [signed-spacing comparison](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md) suggests checking where a common registration is real; here that check is (u−1)^p=−1. The [stable-Frobenius cycle alignment](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md) gives a different example in which pooled information uses common named addresses rather than counts. The [Rule 90 submask and endpoint calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0ca804baa14d72b5106124f8178897be478633/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md) suggests retaining the exact characteristic-p binomial labels before pooling; here labels beyond degree p−1 genuinely alias.
- This neither bounds actual prime runs nor verifies an arithmetic certificate. The next test is to mix multiple slot-weight residues without discarding their separate head factors.

## Direct rank replay

The rows below use the shear in the original variables, rather than passing to the normalizing parameter t. They reproduce both examples and 780 further cases with varying thicknesses and sparse admissible N.
```js
const check=(p,D,a,b,c,N)=>{
const M=x=>(x%p+p)%p;
const times=(a,b)=>{const out=Array(c).fill(0);for(let i=0;i<c;i++)for(let j=0;j+i<c;j++)out[i+j]=M(out[i+j]+a[i]*b[j]);return out};
const vec=(a)=>Array.from({length:c},(_,i)=>M(a[i]??0));
const coeff=Array(p).fill(0);let bin=1;for(let i=1;i<p;i++){bin=bin*(p-i+1)/i;coeff[i]=((-1)**i)*bin/p;}
const pow=(a,n)=>{let r=vec([1]);for(let i=0;i<n;i++)r=times(r,a);return r};
const C=vec(coeff),xp=vec([-1,1]),R=new Map(),U=new Map();let cols=0;
for(const n of N){if(n<a||D-n<b)continue;
 for(let i=0;i*p<=n;i++)for(let j=0;j*p<=D-n;j++){
  cols++;let S=U.get(i+j)||new Set();S.add(i%p);U.set(i+j,S);
  const row=Array(c*(1+Math.floor(D/p))).fill(0);let m=1;
  for(let k=0;k<=i;k++){
   const A=times(pow(xp,n-i*p),pow(C,i-k));
   for(let h=0;h<c;h++)row[(j+k)*c+h]=M(A[h]*m*((-1)**k));
   m=m*(i-k)/(k+1);
  }
  for(let k=0;k<row.length;k++)if(row[k]){
   if(!R.has(k)){R.set(k,row);break;}
   const z=R.get(k);let f=0;while(M(z[k]*f+row[k]))f++;
   for(let h=k;h<row.length;h++)row[h]=M(row[h]+f*z[h]);
  }
 }
}
return {cols,rank:R.size,pred:[...U.values()].reduce((s,S)=>s+Math.min(c,S.size),0)};
};
const x=check(5,20,3,3,3,[5,10,15]), y=check(5,10,3,3,2,[4,5,6]);
if(x.cols!==25||x.rank!==12||y.cols!==8||y.rank!==5||y.pred!==4)throw Error("example");
let checked=0,seed=194;
for(const p of [3,5,7])for(let D=p;D<=3*p+2;D++)for(let rep=0;rep<20;rep++){
 seed=(1664525*seed+1013904223)>>>0;
 const a=1+seed%p,b=1+(seed>>>6)%p,c=1+(seed>>>12)%p,r=(seed>>>18)%p,N=[];
 for(let i=r;i<=D;i+=p)if((seed>>>(i%21))&1)N.push(i);
 const z=check(p,D,a,b,c,N);
 if(z.rank!==z.pred)throw Error([p,D,a,b,c,N,JSON.stringify(z)]);
 checked++;
}
console.log(x,y,checked);
```
