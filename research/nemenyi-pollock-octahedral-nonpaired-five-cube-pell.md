# A non-paired Pell family of seven distinct octahedral summands

The [fixed-center tetrahedral Pell family](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) has targets m³. On the octahedral side use **5m³**, hold the three reserved indices at m−1,m,m+1, and keep the other four centered at m. There are infinitely many roots with solutions in seven distinct positive indices; in this chart **no root that admits a solution can have a paired (zero-cubic) solution**. This is a family of targets, not the seven-octahedral conjecture.

Let O_j=j(2j²+1)/3 and use the [Hadamard FCC coordinates](https://github.com/eliottcassidy2000/math/blob/92f6b1956f9b9e9730e1ecc4ba9574e8f15e307a/research/nemenyi-pollock-fcc-bcc-pythagorean-islands.md) A,B,C for the four flexible indices m+(±A±B±C)/2 with an even number of sign changes. Set Q=A²+B²+C². Expansion of the four companions and of the consecutive triple shows that the target equation is exactly

    6mQ + 6ABC = m(m²−19).

Indeed the four companions contribute 4O_m+2mQ+2ABC and the other three contribute 3O_m+4m. The odd residue obstruction comes before the Pell equation: O_j≡j mod 4, so the seven indices have sum 7m and 5m³≡3m mod 4. This forces m≡0 mod 4; if ABC=0 the displayed equation would give 6Q=m²−19, impossible since the right side is odd. In particular this excludes the Pythagorean plane for all solutions in the reserved chart, not only those constructed below. Further, on any of these roots the invariant forces v₂(ABC)=v₂(m)−1, because m²−19−6Q is odd.

## An explicit Pell line in the full chart

Set m=12K, (A,B,C)=(U+R,U−R,2K) with R=64. The equation is

    120K²−13U² = 11R²+19 = 45075.

The seed (K,U)=(20,15) satisfies it. Iterate

    (K,U) ↦ (79K+26U, 240K+79U).

The norm preservation is 79²−1560·2²=1. The step keeps K even and U odd, so the FCC congruence holds. The seven indices are

    13K+U, 11K+64, 11K−64, 13K−U, 12K−1, 12K, 12K+1.

At the seed they are 275,284,156,245,239,240,241. The total is 69,120,000=5·240³. After the first step K≥1970 and the norm equation gives 3K<U<4K. Thus 13K+U>12K+1>12K>12K−1>11K+64>11K−64>13K−U>0; all seven are positive and distinct. This verifies the family for every iterate, without relying on a finite positivity scan. The sequence strictly increases.

Both branches of the two Pollock problems now have a literal counterpart to the Pythagorean paired seam: a positive family where the cubic term cannot be discarded. The FCC condition controls the half-sum formula; the BCC sheet lock controls the possible mean modulo 1. Neither feature supplies coverage for arbitrary targets or variable reserved indices.

```js
const O=x=>x*(2n*x*x+1n)/3n;
let K=20n,U=15n;
for(let j=0;j<24;j++){
 const m=12n*K, x=[13n*K+U,11n*K+64n,11n*K-64n,13n*K-U,m-1n,m,m+1n];
 if(120n*K*K-13n*U*U!==45075n || new Set(x).size!==7 ||
    x.some(a=>a<=0n) || x.reduce((s,a)=>s+O(a),0n)!==5n*m*m*m)throw Error(j);
 [K,U]=[79n*K+26n*U,240n*K+79n*U];
}
```
