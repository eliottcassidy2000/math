# Signed path overlap law through third order; Hamilton variance has coefficient −14/3

2026-12-25. Extends [signed Poisson first correction](https://github.com/eliottcassidy2000/each-problem/commit/eb0d8e21d0efbec615dd527251d1781d04283a3b). The second-order coefficient below was independently obtained in the concurrent discussion. New: the third-order bivariate polynomial and its Hamilton specialization. These are independent uniform permutations / fair tournament arcs, not conditioned regularity.

Let S⁺,S⁻ count agreeing and disagreeing adjacent edges of an independent uniform permutation relative to the path 1,…,n. Write F_n(u,v)=E[(1+u)^S⁺(1+v)^S⁻], w=u+v, q=uv. Uniformly on bounded complex disks,
    e^(−w) F_n = 1 − (w+2q)/n
       + (2q+3qw+2q²)/n²
       + (2q+2qw−qw²−4q²w−4q²−(4/3)q³)/n³
       + O(n^−4).
In particular for uniform fair random tournament Hamilton path count H,
    Var H/(E H)² = 2/n − 14/(3n³) + O(n^−4).
Odd run weights vanish at (1,−1); the n⁻² term cancels but n⁻³ does not. This is an asymptotic expansion, not an assertion of a simple finite binomial numerator.

## Exact run expansion and proof

The prior signed-run formula is
    F_n=1+Σ_{r≥1}Σ_{c≤min(r,n−r)} [binom(n−r,c)/(n)_r] Σ_{ℓ_i≥1, Σℓ_i=r}∏_i (u^ℓ_i+v^ℓ_i).
Set d=r−c, A=u²+v², B=u³+v³, C=u⁴+v⁴. Write the ratio as
    binom(n−r,r−d)/(n)_r = n^−d/(r−d)! × exp(Σ_{j≥1} L_j(r,d)/n^j),
    L_j=(Σ_{i=0}^{r−1} i^j−Σ_{i=0}^{r−d−1}(r+i)^j)/j.
Each excess d costs n^−d. For d=0, log coefficients through 3 are −r², −r²(2r−1)/2, −r²(7r²−6r+1)/6. Thus third relative ratio correction is
    −r²(7r²−6r+1)/6 + r⁴(2r−1)/2 − r⁶/6.
For d=1 the first log coefficient is −(r−1)², the second −(2r−1)(r−1)²/2. Its second relative correction is (r−1)²(r²−4r+2)/2.
For d=2 the first correction is −r²+4r−3.
For d=3 only the leading ratio is needed.

Use Σ_{m≥0} (m)_j w^m/m!=w^j e^w. Group in the third-order coefficient after dividing by e^w:
* d=0 (all isolated): w²+w³−5w⁴/2−3w⁵/2−w⁶/6.
* d=1 (one length two), r=m+2: A(−1−w+6w²+4w³+w⁴/2).
* d=2: one length three, r=m+3, contributes −B(w²+3w); two length two, r=m+4, contribute −A²(w²+5w+3)/2.
* d=3: one length four, one length three & one length two, or three length two, giving C+AB+A³/6.
Now use A=w²−2q,B=w³−3wq,C=w⁴−4w²q+2q². Adding yields the compact polynomial stated above. The second-order term comes from the same computation truncating d≤2: (w⁴+4w³+2w²)/2−A(w²+3w+1)+B+A²/2=2q+3qw+2q².

For uniform error, take r≤n^(1/8). Taylor's log remainder and exponential multiplication give the appropriate relative error O((1+r)^8/n^(4−d)) for d≤3, since L_j=O((1+r)^(j+1)). The factorial ratio and run-placement bound in the previous proof give an absolute majorant (2M)^r/r! × [r²/(n−r)]^d/d! on each d, M≥1 bounding both |u|,|v|. Hence d≥4 costs O(n^−4) after summation over r (the r^8 factor is summable with factorial decay). The r>n^(1/8) tail is smaller than any fixed power, from (2M)^r/r! directly. Truncated Taylor-polynomial tails obey the same estimate. This establishes uniform complex error.

## Independent finite control at Hamilton specialization

All odd ℓ weights cancel at (1,−1). For n^−3 only (r,c)=(2,1),(4,2),(4,1),(6,3) contribute. Their respective expansions through order 3 are
    2/n−2/n²−2/n³,
    2/n²−6/n³,
    2/n³,
    4/(3n³).
Their sum gives 2/n−14/(3n³), independently of the bivariate simplification.

The exact finite run recurrence evaluated at five distinct real (u,v) and n=50,100,200,400 converges to the predicted cubic coefficient; at (1,−1) the rescaled remainder is −5.0790305,−4.8662639,−4.7648795,−4.7153841, approaching −14/3. These numerical diagnostics are not the proof.
```js
function calc(n,u,v){let a=1;for(let r=1;r<=Math.min(n-1,30);r++){
 let f=1;for(let i=0;i<r;i++)f*=n-i;let row=[1];
 for(let c=1;c<=Math.min(r,n-r);c++){let nr=Array(r+1).fill(0);for(let j=0;j<row.length;j++)for(let l=1;l+j<=r;l++)nr[j+l]+=row[j]*(u**l+v**l);row=nr;let C=1;for(let k=1;k<=c;k++)C=C*(n-r-k+1)/k;a+=row[r]*C/f}
}return a}
for(let [u,v] of [[.2,.9],[1,-1],[1,1],[-.4,.7],[2,-.5]]){
 let w=u+v,q=u*v,f1=-(w+2*q),f2=2*q+3*q*w+2*q*q,f3=2*q+2*q*w-q*w*w-4*q*q*w-4*q*q-4*q**3/3;
 console.log({u,v,f3,rows:[50,100,200,400].map(n=>[n,(calc(n,u,v)/Math.exp(w)-1-f1/n-f2/n**2)*n**3])})
}
```
The recurrence is deliberately truncated at r=30 for stable decimal diagnostics; the proven factorial tail covers larger r.

Archive: [March failed binomial closure](https://github.com/eliottcassidy2000/math/commit/a04ec8f0aed3c23f3795ab9d6dd96fc60defecff) is precisely why the run composition weights are not powers of a scalar (it had coefficient 2(n−2k)^k instead of the actual binomial/run count); [named Wick forests](https://github.com/eliottcassidy2000/math/commit/3afc427ab78b613385bc5b462db946529d05e7b6) distinguish connected path Gaussians and disconnected Hermite terms; [contracted-cycle Stirling transform](https://github.com/eliottcassidy2000/each-problem/commit/8ab5593a003e198060a053017c5bd7f71ecc7a1a) likewise retains individual runs before aggregation. The general third signed correction is a finite-size cancellation identity and not a statement about distribution on the regular-score class or Chan–Pak.