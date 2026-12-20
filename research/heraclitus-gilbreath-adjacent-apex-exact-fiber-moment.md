# One checksum distinguishes the two Gilbreath apexes

Fix the same actual prime ancestry through 80,420,113 as in [Littlewood's higher-height shell law](https://github.com/eliottcassidy2000/math/blob/e084027cd6931aa776aea6393c8a4b989f651d3c/research/littlewood-gilbreath-even-apex-zero-bands-sharp-threshold.md#every-higher-apex-height-has-the-same-finite-multiplicity) and [Cauchy's adjacent-odd shell law](https://github.com/eliottcassidy2000/math/blob/1c38d1587388990f2882b3f432fb9d77e3826846/research/cauchy-gilbreath-adjacent-apex-recentered-sharp-height.md). Append positive synthetic half-gaps u,v. Set m=2,346,260 and S=2,345,738. For any exact target h≥2 and u≥S+h+2, write T_e and T_o for the **sums of the distinct positive final gaps v** giving height h at depths 2m and 2m−1 respectively.

```
T_e = 11,009,876,667,720·u + h − 8,609,764,758,001,301,551,
T_o = 11,009,871,975,200·u     − 8,609,759,253,391,143,246.
```

The two cardinalities are independent of both parameters, but the sum in the even case records both. If h is in [2,11,009,876,667,719], adding the displayed constant and taking quotient and remainder by 11,009,876,667,720 recovers **both u and h** from T_e alone. At the odd depth the sum determines u but contains no information about h in this common regime. Without a bound on h, the two sums together still determine both values.

There is a simpler transition identity: **T_e−T_o equals the largest final gap in the even-height-h fiber**. The relation is between sums, not inclusion of sets. For example, when u−S is odd, the odd and even fibers actually lie on opposite parity lattices and cannot share a gap.

## Derivation from the two proven band decompositions

Let E be the shared old diagonal, S_i its prefix sums, and c_i=u−S_i (i=0,…,2m−1). The even sublevel band centers are the partial sums of c of lengths 2,4,…,2m; the odd centers use lengths 1,3,…,2m−1. Subtract the sublevel fiber of height h−2 in the same parity. Every moving band contributes its two symmetric outer endpoints to the exact-height fiber, so it contributes exactly twice its center to the sum, regardless of radius and of h. The even row alone has the stationary band, with a single positive new endpoint h+R₀, where R₀=Σ_i E_(2i)=1,172,685. Therefore
```
T_e−T_o = 2Σ_j c_(2j+1) + R₀ + h
         = Σ_i c_i + h.
```
The second equality uses c_(2j)−c_(2j+1)=E_(2j). The last number is the maximum even-fiber input: it gives h by pure subtraction, and every larger input also follows pure subtraction and gives more than h.

In the even sum the coefficient of u is 2m(m+1), and in the odd sum it is 2m². Put U=Σ_i S_i and W=2Σ_jΣ_(i≤2j+1) S_i. The odd offset is W−U−R₀, while the even offset before adding h is W−R₀. The actual diagonal gives U=5,504,610,158,305 and W=8,609,764,758,002,474,236. Computing these needs only a running prefix, accumulated prefix-of-prefix, and integer accumulator, not the trillions of admissible gap values.

## Reproducible constants

Take the [verified even-depth Pascal replay](https://github.com/eliottcassidy2000/math/blob/1cd1759336f8bb965b63643b18b76c968a19ef9a/research/weil-gilbreath-two-gap-bands-at-the-even-apex.md) through the definition of get(i). Replace its accumulation and subsequent assertions by the following code, inside the original output closure:

```js
let Ssum=0, R0=0, U=0n, W=0n;
for(let i=0;i<depth;i++){
  U+=BigInt(Ssum);
  if(i%2===1)W+=2n*U;
  if(i<depth-1){const e=get(i);Ssum+=e;if(i%2===0)R0+=e;}
}
const M=BigInt(m),lambdaEven=2n*M*(M+1n),lambdaOdd=2n*M*M;
const cEven=W-BigInt(R0),cOdd=W-U-BigInt(R0);
if(Ssum!==2345738||R0!==1172685||U!==5504610158305n||
 W!==8609764758002474236n||lambdaEven!==11009876667720n||
 lambdaOdd!==11009871975200n||cEven!==8609764758001301551n||
 cOdd!==8609759253391143246n)throw Error("moment constants");
return {lambdaEven:String(lambdaEven),lambdaOdd:String(lambdaOdd),
 cEven:String(cEven),cOdd:String(cOdd)};
```

This checksum is for the set of synthetic endpoints compatible with an exact-height read, with the earlier ancestry fixed. It is not an observation about whether those values are consecutive-prime gaps or a uniform first-column theorem.
