# Exact integral thin set on the quadratic octahedral section

[Cauchy's moving-radius polynomial](https://github.com/eliottcassidy2000/math/blob/c8cc1c7261ecd0babf8fe2225938769e39fbed82/research/cauchy-pollock-octahedral-quadratic-parameter-moving-radius.md) gives actual positive distinct seven-term packets for 5m³ with total index 7m and one frozen axis. The cited construction uses t=1+534992n. Classifying all integral packets on the *same polynomial section* gives sixteen times the root-count leading constant of that progression.

Use t and the original coordinates x,y,s in the cited formula (s is the signed anchor radius). An integral packet implies m,s integral and 2x,2y integral, by the Hadamard inverse. The three explicit coordinate formulas give
```
2160t = 29m−2306−174s,
8454t = 348x−29m+2306,
2102t = 29m−2306−232y.
```
The three multipliers have gcd 2. Thus 2t is integral even if t was initially only assumed real. If 2t is odd, the nonconstant part of m=160+(4018887/33437)(t²−1) has 2-adic valuation −2, so m is not integral. Consequently t must itself be integral.

For integer t all seven indices are integral exactly at
```
t ∈ {1,3} mod 8,      t ≡ 1 mod 29,      t ∈ {−1,1} mod 1153.
```
This is a complete check: expanding the seven rows in t, every reduced coefficient denominator divides D=534992=16·29·1153; hence checking one period suffices. The CRT description gives least period P=267496 and four classes. The compact replay below uses the original coefficient rows with n=(t−1)/D and checks all residues without rounding. Each of the seven quadratics has positive leading coefficient; all pairwise differences have nonzero quadratic coefficient. The supplied coefficient inequalities give positivity and distinctness for |t|≥15; the only smaller permitted t is 1, whose packet is the seed. A negative s only swaps the two outer anchors.

The root value strictly increases with |t|. Negating t sends the 29-class 1 to −1, so no two admissible parameters give the same root. There are eight allowed classes of |t| modulo P, four from each sign, and the exact number of positive distinct roots up to X on this section is
```
(8/(P sqrt(4018887/33437))) sqrt(X) + O(1).
```
This exhausts the specified polynomial section, not other choices of affine axis or anchor radius. Compare the [sharp dyadic fixed-denominator gate](https://github.com/eliottcassidy2000/math/blob/1474521e0faa051ffba6697f9f88e384eda9e7c7/research/hardy-pollock-octahedral-fixed-ratio-denominator-gate.md): the moving outer radius gives a separate integral condition, and the allowed arithmetic addresses cannot be recovered merely by knowing the fixed ratio.

```js
const D=534992n, P=267496;
const V=[["160","128604384","34401158302464"],["159","113811600","28667631918720"],["161","143397168","40134684686208"],["202","171584142","43718138676048"],["180","133051922","30817704312624"],["120","108081298","33684467504496"],["138","101700174","29384322716688"]].map(v=>v.map(BigInt));
const integral=t=>V.every(([a,b,c])=>(b*(t-1n)*D+c*(t-1n)**2n)%(D*D)===0n);
const res=[];
for(let t=0;t<Number(D);t++){
 const yes=[1,3].includes(t%8)&&t%29===1&&[1,1152].includes(t%1153);
 if(integral(BigInt(t))!==yes)throw Error("congruence");
 if(yes)res.push(t);
}
if(res.length!==8||new Set(res.map(t=>t%P)).size!==4)throw Error("period");
const abs=x=>x<0n?-x:x;
const Q=V.map(([a,b,c])=>[a*D*D-b*D+c,b*D-2n*c,c]);
for(const [a,b,c] of Q)if(c<=0n||15n*abs(c)<=abs(a)+abs(b))throw Error("positivity");
for(let i=0;i<Q.length;i++)for(let j=0;j<i;j++){
 const [a,b,c]=Q[i].map((x,k)=>x-Q[j][k]);
 if(!c||15n*abs(c)<=abs(a)+abs(b))throw Error("distinct");
}
```
