# The latest-odd word gives the sharp carry at a Collatz first crossing

The [split compactification](https://github.com/eliottcassidy2000/math/blob/06de830b321191efa362cbce5ce4a11ff5d52c87/research/collatz-split-compactification-survivor-boundary.md) distinguishes a coefficient crossing from an actual first drop by an affine carry. Its carry estimate can be made exactly sharp over words, with a single explicit maximizer at each odd count.

Use the shortcut and put β=log₂3. Let w have s odd steps at its first coefficient crossing, at length L. Number odd positions from j=0 through s−1, and let i_j be the zero-based time just **before** the j-th odd step. Because all earlier prefixes survive, 3^j≥2^i_j, so i_j≤floor(βj). The crossing step is even (an odd step multiplies the slope by 3/2). Hence there are s odds already at length L−1, and the two boundary inequalities force
```
L = floor(βs)+1.
```
This is also correct for s=0.

The carry C in T^L(n)=(3^s n+C)/2^L is
```
C = sum_{j=0}^{s-1} 2^i_j 3^(s-1-j).
```
Every summand increases strictly with its own position. Put the odds simultaneously at i_j=floor(βj), leaving the other steps even. This word is legal as a symbolic first-crossing word: between one odd and the next, the last pre-odd index is exactly the last integer time for which that count's slope can stay at least one. After the last odd the even steps reach L−1 without crossing, and then cross at L. Thus the unique maximizer is the **latest-odd mechanical word** and the exact maximum is
```
C_max(s) = sum_{j=0}^{s-1} 2^floor(βj) 3^(s-1-j).
```

## What this certifies at integer height

Put D=2^L−3^s. Every positive integer n with such a first coefficient crossing and n>C_max(s)/D drops at that crossing, regardless of its position in the parity cylinder. If n is below this uniform bound, keep its actual C, together with the congruence (T^L(n)−n)·2^L≡C (mod D) from the marked receipt. Maximizing over symbolic words does not claim there is a small admissible positive integer in the maximizing cylinder.

The earlier normalized s/3 upper bound is improved sharply:
```
C_max(s)/3^s = (1/3) sum_{j=0}^{s-1} 2^(-frac(βj))
             = s/(6 ln 2) + o(s).
```
For the last equality, fractional parts of jβ are equidistributed: for each nonzero integer Fourier mode the normalized geometric sum tends to zero because β is irrational. Approximation of the Riemann-integrable function 2^(-x) gives its integral 1/(2 ln 2). The new coefficient is about 0.24045 rather than 1/3. This sharpens the numerator, not the small-divisor D.

For the odd members of the three pairs, the crossings at 3 and 11 use the maximizing words 1100 and 11010. At 31 the first crossing has (L,s)=(56,35); it is not the maximizing word. The true carry is 106346764803351611, the maximum is 425099166531535367, and D=22026048938928229. Consequently **every** first-crossing cylinder at length 56 drops at once for any seed n≥20 for which it is the first coefficient crossing. The actual 31 seed drops to 23. The even members 4,10,32 have C=0 and drop in one step. These are first-drop tests, distinct from both first meetings and the [31/32 simultaneous reverse-tape cutoff](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md).

## Exact replay

```js
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
function actual(n){let z=n,c=0n,s=0,t=0;while(3n**BigInt(s)>=2n**BigInt(t)){
 const b=z%2n;c=(1n+2n*b)*c+b*(2n**BigInt(t));s+=Number(b);t++;z=T(z);
}return [t,s,c,z];}
function upper(s){let q=1n,p=1n,C=0n;for(let j=0;j<s;j++){
 while(2n*p<=q)p*=2n;C=3n*C+p;q*=3n;
}return C;}
for(const [n,L,s,c,U,z] of [[3n,4,2,5n,5n,2n],[11n,5,3,23n,23n,10n],
 [31n,56,35,106346764803351611n,425099166531535367n,23n]]){
 const [l,h,d,y]=actual(n);if(l!==L||h!==s||d!==c||y!==z||upper(s)!==U)throw Error(String(n));
}
if(425099166531535367n/22026048938928229n!==19n)throw Error("height cut");
```

The [horned-sphere gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4faead6b7fac62badc11c74121b4bee281406267/marked-tournament-projection/alexander-horned-sphere-marked-gluing-obstruction.md) motivates retaining ordered stages. Here the order does quantitative work: moving any odd step earlier strictly decreases the carry, though it leaves final parity count and slope untouched. The [directed boundary-circle test](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md) says what has to vanish at infinity; the estimate only certifies a crossing after a finite coefficient crossing is actually available. It cannot exclude positive seeds with no coefficient crossing.
