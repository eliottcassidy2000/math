# A nonaffine Hoffman–Singleton incidence deletion gives a 4-factor of spectral gap >6/5

[Fermat's exact three-lie decoder](https://github.com/eliottcassidy2000/math/blob/7c930bb27170cc8e8bae354f719345303252f89f/research/hoffman-singleton-arbitrary-cut-exact-budget.md) chooses one missing line per point with slope m=x, leaving a bipartite 4-factor. That affine deletion has gap exactly 3−sqrt(5), not just at least that amount. A different perfect matching gives gap **strictly >6/5**. Thus the incidence frame itself does not impose the affine spectral bottleneck. This increases certified cut margins rather than changing the already optimal read count.

## Why the affine deletion saturates its norm bound

Over F₅ take the cross graph y=mx+c, with points (x,y), lines (m,c). Fourier transform in y and c. In mode k the remaining biadjacency has entries ω^(kxm) off x=m, where ω is a fixed primitive fifth root. Multiply row x and column m by ω^(−kx²/2) and ω^(−km²/2), respectively. These unitary diagonal operations transform the block to the circulant with entries ω^(−k(x−m)²/2) off the diagonal. In its constant mode at k=1 the eigenvalue is 2ω²+2ω³=−(1+sqrt(5)). Thus the triangle inequality bound sqrt(5)+1 for the largest nonconstant singular value is attained.

More generally, choosing m=p(x) for a permutation p has two chart types under independent affine changes of the x and m axes: twenty affine p and one class of one hundred nonaffine p, represented by transposing 3 and 4. These are exactly the double cosets of AGL(1,5) in S₅ (enumeration below). For this nonaffine representative the largest nonconstant squared singular value is strictly between 879/100 and 44/5, so this restricted family is better than the affine family but cannot achieve gap 6/5.

## Unrestricted deletion and exact certificate

Index the point (x,y) by 5x+y, and the line (m,c) by 5m+c. Delete the one incident line per point specified by this literal list:
```
5, 21, 7, 3, 9, 0, 22, 23, 11, 20, 8, 1, 13, 17, 18, 16, 24, 2, 12, 15, 6, 19, 14, 10, 4
```
The list is a permutation of the 25 line indices, and all chosen incidences satisfy y=mx+c. Let M be the remaining biadjacency and G=MMᵗ. The largest eigenvalue on the mean-zero subspace lies strictly between 783/100 and 196/25, certified by exact integer congruence tests on the basis e_i−e_24. The endpoint checks in the replay use only Bareiss elimination with exact division. For the upper bound the shifted Gram on that basis is positive definite. For the lower bound the first nonpositive pivot is strictly negative (asserted in the exact replay), proving that the shifted Gram is not positive semidefinite. Since sqrt(196/25)=14/5, this proves the claimed gap.

This factor has at least 10 crossing edges on every smaller shore of size ≥10, at least 14 for size ≥14, and at least 16 for size ≥21. Use (6/5)s(1−s/50), increasing for s≤25, and round to an even boundary. The restricted minimum over all shores of size ≥3 is still 8: the three-vertex path attains it, and the previous C₄-free small-shore argument applies verbatim. The choice improves the expansion without making the minimal two- or three-vertex local contacts disappear.

```js
function pd(p,U,V){
 const G=(i,j)=>{
  const x=i/5|0,y=i%5,u=j/5|0,v=j%5;let n=0;
  for(let m=0;m<5;m++)if(5*m+((y-m*x)%5+5)%5!==p[i]&&5*m+((v-m*u)%5+5)%5!==p[j]&&(y-v-m*(x-u))%5===0)n++;
  return n;
 };
 const B=Array.from({length:24},(_,i)=>Array.from({length:24},(_,j)=>BigInt(U*((i===j?1:0)+1)-V*(G(i,j)-G(i,24)-G(24,j)+G(24,24)))));
 let den=1n;
 for(let i=0;i<24;i++){
  const z=B[i][i];if(z<=0n){if(z===0n)throw Error("zero pivot");return false;}
  for(let j=i+1;j<24;j++)for(let k=i+1;k<24;k++){
   const w=z*B[j][k]-B[j][i]*B[i][k];
   if(w%den)throw Error("not exact");B[j][k]=w/den;
  }
  den=z;
 }
 return true;
}
const literal=[5,21,7,3,9,0,22,23,11,20,8,1,13,17,18,16,24,2,12,15,6,19,14,10,4];
function check(p){
 if(new Set(p).size!==25 || p.some((j,i)=>((i%5)-(i/5|0)*(j/5|0)-j%5)%5))throw Error("matching");
}
function fromAxis(q){
 return Array.from({length:25},(_,i)=>{const x=i/5|0,y=i%5,m=q[x];return 5*m+((y-m*x)%5+5)%5;});
}
const affine=fromAxis([0,1,2,3,4]), transposed=fromAxis([0,1,2,4,3]);
check(affine);check(transposed);check(literal);
if(!pd(literal,196,25)||pd(literal,783,100)
   ||!pd(transposed,44,5)||pd(transposed,879,100))throw Error("spectral bracket");
function perm(a){return a.length===0?[[]]:a.flatMap((x,i)=>perm(a.slice(0,i).concat(a.slice(i+1))).map(t=>[x,...t]));}
const P=perm([0,1,2,3,4]), A=P.filter(q=>q.every((x,i)=>x===(q[0]+i*(q[1]-q[0])+25)%5));
const orbit=q=>new Set(A.flatMap(p=>A.map(r=>r.map(x=>p[q[x]]).join(""))));
if(A.length!==20||orbit([0,1,2,4,3]).size!==100
   ||[...orbit([0,1,2,4,3])].some(x=>A.some(p=>p.join("")===x)))throw Error("orbits");
```

The literal matching was located by a seeded finite search over matchings; neither that search nor the bracket asserts an optimum over arbitrary matchings. For the small affine-chart classification, changes x'=ax+b and m'=cm+d preserve incidence after setting y'=acy+ad x and c'=ac c_old−bc m−bd. They act on p by the two affine compositions used in the replay.

**Archive transfers.** [Dyadic marked clocks](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) distinguish two identical period charts by the integral operator rather than its rank; both deletions here give degree four, but the exact shifted Gram separates them. [Ternary Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) handle exceptional charts using local coordinates before multiplying data; the k=0 Fourier chart here must be removed before testing expansion. The [Rule 30 seam pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) uses a cross-wing comparison outside a single phase register; the unrestricted matching similarly leaves the same-slope-per-address subfamily and crosses its spectral ceiling.
