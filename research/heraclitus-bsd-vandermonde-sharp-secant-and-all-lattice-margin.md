# Exact Vandermonde secant gap and a margin for all lattice configurations

[Hardy's sharp cut curvature](https://github.com/eliottcassidy2000/math/blob/bc34593d6ac56eeb98b63af69f5fadec627225c1/research/hardy-bsd-all-prime-vandermonde-arbitrary-pinned-blocks.md) and [Lagrange's arbitrary-anchor reduction](https://github.com/eliottcassidy2000/math/blob/700d1a132a004e354f8000119c010deb9e19464e/research/lagrange-bsd-log-vandermonde-many-forced-anchors.md) treat the all-prime log-weighted Ferrers model. There are two distinct improvements: an exact sharp endpoint comparison for the full-gap vertices, and a positive perturbation budget even for configurations with spare room distributed over multiple gaps.

Fix one free block with m selected labels and d>0 spare sites. Freeze its exterior labels, L on the left and R on the right, and put k=L+m+R. Let J(c) be log Vandermonde minus linear reward when all spare sites lie after local label c. The sharp secant excess, minimized over all choices of exterior labels with those counts, is
```
G_c = V(L+c) − (1−c/m)V(L) − (c/m)V(L+m)
V(a) = sum_(1≤i≤a, 1≤j≤k−a) log(1+d/(i+j−1)).
```
In fact the exterior correction to each second difference is largest for the nearest L and R marks, by Hardy's monotone telescopes. Subtract the packed-exterior J-profile from the actual J-profile: its second differences are nonpositive. Hence its value lies above its own endpoint secant. In the packed configuration the entire selected set consists of two consecutive packs separated by d vacant sites, so its log Vandermonde is the consecutive baseline plus V(L+c); the linear reward disappears from the secant. This proves the formula and simultaneous equality at all c for packed exterior. If the reward slope can be chosen to tie the two ends, the same sharp gap applies above the better end. For m=3, d=2, L=R=1 and c=1, the exact gap is log(10/3), versus the earlier uniform lower bound log(9/4).

## Extend beyond the full-gap candidates

Write the actual sorted block as a+i+z_i for i=0,…,m−1 with 0≤z_0≤⋯≤z_(m−1)≤d. The full-gap vertices give a specific random representation: choose the cut C with probabilities
```
π_0=z_0/d,   π_c=(z_c−z_(c−1))/d  (1≤c<m),   π_m=(d−z_(m−1))/d.
```
Its expected label vector is the actual configuration. Let M be the diameter of the integer host, with at least one exterior anchor. For positive distances ≤M, log''≤−1/M², so the log of the mean distance exceeds the mean log by at least its variance divided by 2M². The linear height term has zero Jensen gap. Thus if J(z) is the actual score,
```
J(z) − min(J(0),J(m)) ≥ Σ_c π_c G_c
 + [(L+R) Σ_i z_i(d−z_i)
    + Σ_(i<j) (z_j−z_i)(d−z_j+z_i)] / (2M²).
```
Indeed a distance to a fixed exterior point varies by d with the probability indicated by that label's offset. An interior pair differs from its original distance by d exactly when the random cut separates the two labels, an event of probability (z_j−z_i)/d. Exterior–exterior distances contribute zero. This also deals with a translated packed block: its vertex weights can concentrate entirely on the two tied ends, but the exterior variance still charges a strictly positive gap.

For integer labels this yields a uniform local margin for **all noncorners**. If m≥2 and z is nonconstant, use min_{1≤c<m} G_c/d, since the total interior cut probability is at least 1/d. If z is a constant strictly between 0 and d (possible only at d≥2), use (L+R)m(d−1)/(2M²). Take the smaller of the applicable bounds. Any additive perturbation of a whole candidate score by less than half this margin cannot make that noncorner beat both local ends with its exterior frozen. Taking the minimum over relevant block occupancies gives a sufficient global perturbation budget. This does not assert that a given filtered-prime score satisfies the budget, or that the arithmetic endpoint has this optimization problem.

## Replay

40,560 marked comparisons use BigInt cross multiplication on Vandermonde products at the two endpoints and the intermediate cut, so the sharp secant inequality needs no floating-point logarithm.

```js
const combinations=(n,k,j=0)=>k===0?[[]]:Array.from({length:n-k-j+1},(_,i)=>j+i).flatMap(a=>combinations(n,k-1,a+1).map(z=>[a,...z]));
const prod=x=>{let P=1n;for(let i=0;i<x.length;i++)for(let j=0;j<i;j++)P*=BigInt(x[i]-x[j]);return P};
const U=(m,d,c)=>Array.from({length:m},(_,i)=>i+(i<c?0:d));
const E=(L,R,m,d)=>[Array.from({length:L},(_,i)=>i-L),Array.from({length:R},(_,i)=>m+d+i)];
const P=(c,m,d,A,B)=>prod([...A,...U(m,d,c),...B]);
let tests=0;
for(let m=2;m<=6;m++)for(let d=1;d<=4;d++)for(let L=0;L<=3;L++)for(let R=0;R<=3;R++){
 const [A,B]=E(L,R,m,d);
 for(const LL of combinations(5,L).map(z=>z.map(x=>x-5)))for(const RR of combinations(5,R).map(z=>z.map(x=>x+m+d))){
   for(let c=1;c<m;c++){
    const a=BigInt(m),b=BigInt(c);const X=P(c,m,d,LL,RR),Y=P(0,m,d,LL,RR),Z=P(m,m,d,LL,RR);
    const x=P(c,m,d,A,B),y=P(0,m,d,A,B),z=P(m,m,d,A,B);
    if(X**a*y**(a-b)*z**b<x**a*Y**(a-b)*Z**b)throw Error("sharp lower bound");
    tests++;
   }
 }
}
const [A,B]=E(1,1,3,2);
if(3n*P(1,3,2,A,B)!==10n*P(0,3,2,A,B))throw Error("example");
if(tests!==40560)throw Error(tests);
```
