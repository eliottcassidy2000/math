# A ternary septic payment needs exactly 56 flips

For a grade-seven distinct-site Newton switch whose payment is not divisible by 3, the exact minimum is **56 flips**. A residue-only argument allows 54, but matching through the fifth moment already rules it out. The [ternary phase bound](https://github.com/eliottcassidy2000/abstract-structures/blob/4e4818704a1fb8ca08f0cc6711c22bdd59fc8c8c/concepts/marked-integral-lattice/odd-prime-phase-histogram-and-ternary-sextic.md) forces the histogram of a hypothetical 54-flip repair to be a permutation of (27,−27,0), with no cancellations within a residue. By translation and sign reversal the two lists would then lie wholly at residues 0 and 1 respectively. Total mass prevents 55 flips.

## Integer jet obstruction

Suppose the two pure lists have equal size n and match through degree five. Write their generating polynomials as A(z³) and z B(z³). On putting t=z³−1, equality of lower moments is equality of the fifth-order Taylor polynomials of A(1+t) and (1+t)^(1/3) B(1+t). This change of coordinate has nonzero first derivative, so it preserves order of vanishing. Write n,b1,b2,… for the integer Taylor coefficients of B(1+t), beginning at order zero. Because the coefficient of A(1+t) is integral in each order, each convolution coefficient of the product is integral. For j=3,4,5, multiply that coefficient by 729; the resulting row is integral and must vanish modulo 729. Their rows on (n,b1,b2,b3,b4), reduced modulo 729, are
```
  90  -162   486     0     0
-240   360  -648   486     0
 151  -471   342  -324   243
```
The coefficient b_j itself can be ignored after multiplying by 729. The first row plus 63 times the second and 54 times the third is (414,0,0,0,0) modulo 729. Since gcd(414,729)=9, the common size n must be a multiple of 81. This excludes n=27 without searching for physical slots.

## Explicit 56-site witness

Take the multiples of 3 from 0 through 99, omit {6,30,33,36,60,75,84}, and adjoin 41. Take the negative sites to be the reflection of those 28 positive sites about 50. The two lists are disjoint, with the one additional pair in residue 2. The span is 100, an upper bound rather than a global minimal-span claim. The exact binomial jet is (0,0,0,0,0,0,0,−13927760), making the payment prime to 3. The reflection makes the even centered moments equal; the listed omissions arrange equality at the odd centered orders one, three and five.

```js
const holes=new Set([6,30,33,36,60,75,84]);
const A=Array.from({length:34},(_,i)=>3*i).filter(i=>!holes.has(i)).concat(41);
const B=A.map(x=>100-x);
const bin=(x,k)=>{let a=1n;for(let j=1n;j<=BigInt(k);j++)a=a*(BigInt(x)-j+1n)/j;return a;};
const jet=Array.from({length:8},(_,k)=>A.reduce((s,x)=>s+bin(x,k),0n)-B.reduce((s,x)=>s+bin(x,k),0n));
if(new Set([...A,...B]).size!==56||jet.slice(0,7).some(Boolean)||jet[7]!==-13927760n)throw Error("septic mask");
```

This is a frozen switch, with no unreserved placement or prime-gap realization claimed.
