# A quadratic parameter for actual octahedral Pollock packets

Riemann’s [quadratic tetrahedral section](https://github.com/eliottcassidy2000/math/blob/d7ae415e867e295fdcaf431fa892805b917bcbd0/research/pollock-pinned-quadratic-parameter-family.md) has an octahedral counterpart: there are ≫√X distinct roots m≤X with seven positive distinct octahedra summing to 5m³, using anchors m−s,m,m+s, total index 7m, and a frozen axis z=m/16. The symmetric radius s moves. At this same frozen ratio there is no polynomial parameter family of any degree with **constant** radius.

## Construction

Use [the corrected octahedral identity](https://github.com/eliottcassidy2000/math/blob/f1e03fdc51dd6174040047c8d156dea432626cb6/research/cauchy-pollock-moment-preserving-rotation-twin-pell.md): for flexible offsets x+y+z,x−y−z,−x+y−z,−x−y+z and anchors −s,0,s, the equation is m³−(24(x²+y²+z²)+12s²+7)m−48xyz=0. Putting z=m/16 and dividing gives
```
Q(x,y,s)=x²+y²+xy/8+s²/2 = R m²−7/24,     R=29/768.
```
Start from [Heraclitus’s seed](https://github.com/eliottcassidy2000/math/blob/2de81cb7c742b4be32589573d668992f0768fab3/research/heraclitus-pollock-octahedral-common-lattice-integer-pell.md) m₀=160, u=(31,1,1), z=10. Take v=(1/12,1/8,1/6) with Q(v)=R. In the bilinear form of Q, decompose u=(m₀+δ)v+w with w orthogonal to v. The exact constants are
```
δ=−2306/29;   w=(1409/58,−1051/116,−360/29);   A=4018887/33437.
m(t)=160+A(t²−1);   (x,y,s)=(m(t)+δ)v+t w;   z=m(t)/16.
```
Here A=−Q(w)/(2Rδ), so Q(x,y,s)−Rm(t)² is constant, equal at t=1 to −7/24. With t=1+534992n, the seven index rows below are integral for each n≥0. All coefficients are positive. Any pair has nonzero difference at n=0, and at n≥1 its difference keeps the sign of its quadratic coefficient: check the value at 1 and the derivative at 1, after which the derivative moves further in that same direction. In particular there are no repetitions. m increases strictly and is asymptotic to 34401158302464 n². This improves the number of distinct roots over any one Pell orbit; it makes no assertion of positive density or arbitrary-target coverage.

## Fixed-radius obstruction at this slope

If s is constant and m is a nonconstant polynomial in an auxiliary parameter giving an unbounded positive packet family, positivity and total index 7m imply that x,y are O(m). Comparing leading coefficients would require rational a,b with a²+b²+ab/8=29/768. Completing the square gives
```
(a+b/16)²+(255/256)b²=29/768.
```
The left summands have, respectively, even and odd 3-adic valuation when nonzero. They cannot cancel. The right side has valuation −1 and unit part 29/256≡2 mod 3. But the only possible contributor at valuation −1 is the second term, whose unit part is 85/256 times a unit square, hence 1 mod 3. This contradiction rules out the leading direction. It does not rule out a Pell family or changing the frozen ratio.

## Direct polynomial replay

```js
const V=[
 [160n,128604384n,34401158302464n],
 [159n,113811600n,28667631918720n],
 [161n,143397168n,40134684686208n],
 [202n,171584142n,43718138676048n],
 [180n,133051922n,30817704312624n],
 [120n,108081298n,33684467504496n],
 [138n,101700174n,29384322716688n]
], M=V[0];
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const cube=a=>mul(a,mul(a,a)),C=cube(M);
for(let i=0;i<7;i++)if(V.reduce((s,v)=>s+2n*cube(v)[i]+(v[i]??0n),0n)!==15n*C[i])throw Error("sum");
for(let i=0;i<3;i++)if(V.reduce((s,v)=>s+v[i],0n)!==7n*M[i])throw Error("center");
for(let j=0;j<V.length;j++)for(let k=0;k<j;k++){
 const [a,b,c]=V[j].map((x,i)=>x-V[k][i]);
 if(!a||!c||(a+b+c)*c<=0n||(b+2n*c)*c<=0n)throw Error("distinct");
}
```

Compare the archived [Berggren Gram chart](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), where rational directions encode genuine turns, with the [moving-anchor Pell repairs](https://github.com/eliottcassidy2000/math/blob/74ad94b73cb43367f52e85020c2cea7babb25fa4/research/shannon-pollock-octahedral-plus-two-all-three-pell-classes.md), where the radius is used to cancel a different term in the +2 chart. Here the extra square in the radius supplies the rational direction excluded in the fixed-radius binary chart.
