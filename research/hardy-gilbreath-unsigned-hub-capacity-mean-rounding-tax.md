# The omitted signed carry has a positive mean logarithmic dilation cost

For p>10010, compare the [exact one-prime capacity](https://github.com/eliottcassidy2000/math/blob/ad313009ea922144b1802861707dc13112310212/research/weil-gilbreath-widest-gap-exact-one-return-rounding.md) with its unsigned prediction floor(dp/10010)−1. Let F_m be the product of primes individually rejecting every undilated m-return cap-291 word. Let F_m^flat use the unsigned prediction only for p>10010 and leave all smaller factors unchanged. Then
```
(1/X) Σ_{m≤X} log(F_m^flat/F_m) → 14.6307540510097… .
#{m≤X : F_m^flat≠F_m} ∼ 14.6307540510097… · X/log X.
```
All but O(X/log² X) of the erroneous depths have **exactly one** wrongly charged prime. Thus unsigned rounding is correct on density one of depths but incurs a positive average log charge. This is a sharp aggregate of the one-prime wheel correction, not a prime-run theorem.

## A carry moves one prime between adjacent depths

Write M=10010 and use the mandatory divided offsets. In residue class a=p⁻¹ mod M let d(a) be the largest slope and e(a)=1 if at least one tied top gap has negative signed physical difference, zero otherwise. The exact capacity is floor(d(a)p/M)−1+e(a). Thus a prime creates a false factor precisely when e(a)=1 and m=floor(d(a)p/M). For each of the 2,880 fixed unit classes the truncated prime set consists of that arithmetic progression up to (M/d(a))X+O(1).

The [prime number theorem in fixed progressions](https://personal.math.ubc.ca/~andrewr/pubs/EBPAP.pdf) counts the events with multiplicity and, in its Chebyshev form, their logarithms. The constant in both is
```
(1/2880) Σ_{a : e(a)=1} M/d(a).
```
There are 1,434 such classes. The integer replay gives the floor sum 42136571666907984062 at scaling 10^15; the total truncation error before averaging is less than 1,434 units of that scale.

## Removing multiplicity in the depth count

Two distinct residue classes can give the same depth only if their two fixed depth progressions intersect. On each intersection write the two corresponding primes as linear forms of the progression parameter. They cannot be identical, since their residues modulo M differ. If their roots coincide, the forms are proportional and there are only finitely many simultaneous primes: two distinct rationally proportional positive integers cannot both be primes for arbitrarily large parameter. Otherwise [the Selberg upper-bound sieve for fixed polynomial tuples](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) bounds their simultaneous prime parameters by O(X/log² X); a locally inadmissible pair has at most finitely many exceptions. Summing over finitely many class pairs gives the claimed collision bound. The one-class map from its primes to depths is injective because incrementing p by M increments the floor by d(a)>0.

## Replay

Generate `blocks` with the [five-block mandatory-offset replay](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Then run:

```js
const M=10010,com=[...new Set(blocks.flatMap(B=>B[0].filter(o=>B.every(C=>C.includes(o)))))].map(o=>o/6);
const gcd=(a,b)=>b?gcd(b,a%b):a;
let H=0,N=0,z=0n,all=0n;const sc=10n**15n,ys=new Map();
for(let a=1;a<M;a++)if(gcd(a,M)===1){
 const X=com.map(o=>[o===M?M:a*o%M,o]).sort((a,b)=>a[0]-b[0]);
 const ds=X.slice(1).map(([u,o],i)=>[u-X[i][0],o-X[i][1]]);
 const d=Math.max(...ds.map(z=>z[0])),any=ds.some(([x,y])=>x===d&&y<0);
 N++;all+=BigInt(M)*sc/BigInt(d);
 if(any){H++;z+=BigInt(M)*sc/BigInt(d);ys.set(d,(ys.get(d)??0)+1);}
}
if(com.length!==144||N!==2880||H!==1434||z!==42136571666907984062n)throw Error('carry census');
console.log(Number(z)/Number(sc)/N);
```

The logarithmic mean is for the compulsory product, not the extra multipliers that can be required to synchronize a word across permissive primes.
