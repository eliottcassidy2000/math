# Two exact integral normal forms for the ordinary three-divisor box

This extends the [special-fiber no-carry calculation](https://github.com/eliottcassidy2000/math/blob/4361b9233bc27d16891762fdd35a0102ccc9ab3c/research/euclid-bsd-frobenius-diagonal-no-carry-thickness.md), the [marked diagonal staircase](https://github.com/eliottcassidy2000/math/blob/36e980f9ddbf0317db46a831451df9b9dd7d1a11/research/fermat-bsd-fused-bracket-marked-diagonal-carry.md), and the [four-digit sector split](https://github.com/eliottcassidy2000/abstract-structures/blob/19b30867c4cb83b08a2c1e17e9df6332f30dc068/abstract-concepts/bsd-diagonal-cutoff-four-digit-sector-split.md) to arbitrary ordinary thickness and precision. It does not identify the mixed-family maps or verify the reduced endpoint embedding in Chapter 15.

Use the affine pencil coordinates X,Y,Z centered at an étale point of the common special fiber. Set U=X−Z, V=Y−Z, F=X−Y^p, g=Z^p−Z. The quotient in question is U^A=V^B=F^C=p^D=0. The determinant giving U,V,F as formal coordinates is a unit: at fixed U,V the derivative of F in Z is 1−p(Z+V)^(p−1). The identity g=U−F−((Z+V)^p−Z^p) is integral.

- **Zero sector.** Z^p−Z=−Z(1−Z^(p−1)), with the parenthesized factor a unit. Each intermediate term of the binomial expansion has a factor Z. Thus those terms can be moved to the left and absorbed in a unit: g is associated to U−F−V^p. The exact last nonzero power is the largest a+c+j with a<A, c<C, pj<B and v_p(multinomial(a+c+j;a,c,j))<D. Distinct triples land on distinct monomials. The valuation is the total base-p carry count, with a carry of size two counting twice.
- **Nonzero sector.** Z is a unit. Use coordinates (U/Z^p,F/Z^p,T=V/Z). Their Jacobian in the old formal coordinates at the base point is invertible; multiplying by these units preserves the three ideals and their powers. In these coordinates g/Z^p is exactly U'−F'−W(T), with W(T)=(1+T)^p−1. The exact last nonzero power is the largest a+c+j with a<A, c<C and
```
v_p(multinomial(a+c+j;a,c,j)) + min_{b<B} v_p([T^b]W(T)^j) < D.
```
For fixed a,c and power, j is determined, so terms from different (a,c) cannot cancel each other. This formula gives the exact intrinsic cutoff at any precision; no assertion that the termwise staircase is always sharp is needed.

The first killing power is one more in both cases. Multiplying the original g by a unit leaves the image ideals of **each individual power** unchanged inside the corresponding quotient. This is why the coordinate change can be used for a named ordinary audit rather than just comparing two abstract nilpotency lengths.

## Two short consequences

1. For A=C=1 and B≤p, the zero sector is killed at power 1. The nonzero sector is killed at min(B,D): below T^B each factor of W contributes one p, and the coefficient of T^j is exactly p^j. On y²=x³−x+1 at p=5, (0,1) and (1,1) realize both étale sectors. With B=5 and D=4, these give first powers **1 and 4**, despite identical thicknesses and identical special-fiber cutoffs.
2. In the nonzero sector the purely geometric maximum power A+B+C−3 first survives exactly when D exceeds B−1 plus the carry count of (A−1,B−1,C−1), because only the top monomial can appear there and the coefficient of T^(B−1) in W^(B−1) is p^(B−1). In the zero sector the analogous top exponent is A+C+ceil(B/p)−3, with no extra B−1 valuation charge.

The [signed Kummer sensor atlas input](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/gilbreath-signed-shell-kummer-sensor-spectrum.md) separates exact marked integer coefficients from their mod-p support. Here the zero sector is literally a pure-power stencil and the nonzero sector is a binomial stencil. The difference persists even when neither pencil ramifies.

```js
function thresholds(p,A,B,C,D){
 const M=BigInt(p)**BigInt(D), f=[1n];for(let n=1;n<=Math.max(p,A+B+C);n++)f.push(f.at(-1)*BigInt(n));
 const choose=(n,j)=>f[n]/(f[j]*f[n-j]);
 const w=Array.from({length:B},(_,b)=>b>0&&b<=p?choose(p,b):0n);
 let z=Array.from({length:B},(_,i)=>i?0n:1n), both=[1,1];
 for(let j=0;j<B;j++){
   for(let a=0;a<A;a++)for(let c=0;c<C;c++){
    const k=a+c+j, mn=f[k]/(f[a]*f[c]*f[j]);
    if(p*j<B&&mn%M!==0n)both[0]=Math.max(both[0],k+1);
    if(z.some(v=>v*mn%M!==0n))both[1]=Math.max(both[1],k+1);
   }
   z=z.map((_,i)=>w.slice(1,i+1).reduce((s,v,b)=>s+v*z[i-b-1],0n)%M);
 }
 return both;
}
const different=Array.from({length:8},(_,i)=>thresholds(5,4,20,4,i+1));
if(JSON.stringify(different)!=="[[5,5],[10,10],[10,10],[10,11],[10,12],[10,13],[10,14],[10,15]]")throw Error("balanced box");
for(let d=1;d<=8;d++)if(thresholds(5,1,5,1,d).join()!==[1,Math.min(5,d)].join())throw Error("thin box");
```
