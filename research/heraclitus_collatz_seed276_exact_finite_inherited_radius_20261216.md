# Seed 276: the exact finite shared radius within inherited center ratios

[Kaczynski's synchronized seed 276 construction](https://github.com/eliottcassidy2000/math/blob/b75974658842760364b118d60375ba283e041bc2/research/collatz-shared-pell-seed-276-near-product-floor.md) gives a limiting common crop of 84960/41. In the same construction the exact finite common radius, on the forward common Pell subsequence, is
```
R(v) = (40/41)(2124v + 2791),     v >= v0 = 1695745.
```
Here the suborbit is chosen as in the source, retaining its fixed seed divisibilities. This is optimal when the plus phase-8064 center uses an inherited ratio integral at the original seed. It is not an optimality claim over arbitrary refactorizations at later v, changed crops, or menus, and makes no claim about Collatz descent.

## A finite optimum, not just an asymptotic slope

For q=8064/4=2016 and U(v)=2124v+2791 the two center coordinates for ratio t=r/s are U(v)t and qv/t. For reduced positive r/s, integrality at v0 is exactly s|U(v0), r|qv0. The divisor sets have 8 and 288 elements. Exhausting their ratios gives the immediate predecessor of t0=40/41 as t1=85465548/87847931. Crucially
```
t0*t1 = q*v0/U(v0).
```
It is exactly the same product split with the two factors swapped at v0, not a second near-optimal seed factorization. The seed coordinates for t0 are 3513917240 and 3504087468, in that order. If t≥t0, the first coordinate is at least U(v)t0. If t<t0 then t≤t1, and the second coordinate is at least qv/t1. The difference qv/t1−U(v)t0 is zero exactly at v0 and increases strictly, since q/t1−2124t0=2791t0/v0>0. Also qv/t0<U(v)t0 for v≥v0 (check at v0, then compare the slopes). Thus t0 is the unique optimal inherited ratio for every v>v0 where it is integral, and t1 ties exactly at v0.

All the other named center coordinates in the source replay have slope ≤84960/41 and starting value ≤3513917240. For the two exceptional products, put x=v−v0≥0 and retain the source's normalized coefficients α,β,c_i and seed factors a_i,b_i. The four coordinates are bounded above by the lines
```
a_i + a_i(c_i−sqrt(α))x;
b_i(1+β/(2sqrt(α))) + b_i(c_i+sqrt(α))x.
```
The bounds follow by squaring sqrt(α)x+β/(2sqrt(α)) and using β>0. Inserting 3/10^10 < sqrt(α) < 31/10^11 shows by rational comparisons alone that each starting value is below 3513917240 and each slope is below 84960/41. Therefore the physical coordinate bound is attained by the same one phase everywhere on the stated forward suborbit, with additive correction 111640/41 to the limiting linear crop. The feasibility, fixed 14 owners, and distance-three checks use the synchronized menu and orbit already verified in the linked source.

## Integer replay

The following can also be appended to the linked source replay (same variable names). The divisor loop checks the entire predecessor interval without approximate square roots or a ratio heuristic.

```js
const Q = 2016n, U0 = ell*v0+2791n, C0 = 3513917240n;
function divisors(n) {
 const D=[];
 for(let j=1n;j*j<=n;j++) if(n%j===0n) {D.push(j);if(j*j!==n)D.push(n/j);}
 return D;
}
const S0=divisors(U0),R0=divisors(Q*v0);
if(S0.length!==8||R0.length!==288)throw Error("divisor counts");
let near=F(0n);
for(const r of R0)for(const s of S0){
 const t=F(r,s);
 if(gt(F(40n,41n),t)&&gt(t,near))near=t;
}
if(near.join()!==F(85465548n,87847931n).join() ||
 mul(near,F(40n,41n)).join()!==F(Q*v0,U0).join())throw Error("predecessor");
if(U0*40n/41n!==C0 || Q*v0*41n/40n>=C0 || !gt(C,F(Q*41n,40n)))throw Error("binding");
for(let i=0;i<2;i++)for(const [y,R,S] of ratio[i]){
 const r=BigInt(R),s=BigInt(S),q=BigInt(y)/4n,U=ell*v0+data[i][0];
 if(U*r>C0*s||q*v0*s>C0*r)throw Error("center intercept");
}
const lo=F(3n,10000000000n),hi=F(31n,100000000000n);
if(!gt(alpha,mul(lo,lo))||!gt(mul(hi,hi),alpha))throw Error("sqrt interval");
for(let i=0;i<2;i++){
 const [,,a,b]=data[i],c=[b1,b2][i];
 if(!gt(F(C0),F(a))||!gt(F(C0),mul(F(b),add(F(1n),div(beta,mul(F(2n),lo)))))||
    !gt(C,mul(F(a),sub(c,lo)))||!gt(C,mul(F(b),add(c,hi))))throw Error("exception bounds");
}
```
