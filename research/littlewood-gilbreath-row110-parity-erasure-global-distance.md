# Exact row 110 cannot erase a small group of raw parities

The [paired-sum wheel certificate](https://github.com/eliottcassidy2000/math/blob/d6664662171c985e45d17c6e667efb1acbd5fb2f/research/lagrange-gilbreath-no-parity-paired-sum-wheel-row-two.md) explains why changing the parity of a single measured split spoils exact seed equality. There is a global sharp version: two raw parity words on the 262,144-gap prefix that give the same entire row-110 parity are either identical or differ in at least **4,096 raw parity positions**. Exactly **192** disagreement patterns attain the minimum. This statement is only about the parity screen; equality of all integer seed heights may impose further constraints.

## Necessity and exact support

Work over `F_2`. Let x be the symmetric difference of two raw parity words. Equality at depth d means `Delta^d x=0` on the open tape, with forward difference `Delta=I+S`. For P the least power of two ≥d, applying the remaining P−d differences implies `x[i+P]=x[i]` wherever both sites exist. For N≥P+d, every starting position in a full period is seen by the depth-d test. Hence the first period is exactly a cyclic kernel word. Conversely a P-periodic solution of that cyclic condition passes the entire open-tape check.

Represent one period by a polynomial of degree less than P in `F_2[X]/((1+X)^P)`. Cyclic shift is multiplication by X or X inverse depending on indexing, and the two yield the same divisibility condition: the period polynomial is divisible by `(1+X)^(P−d)`. When P=d this imposes no constraint, and the minimum nonzero support is one site per period. Otherwise 1≤P−d≤P/2 and every nonzero period has even weight. A pair at positions a,b works precisely when `2^v_2(b−a) ≥ P−d`: in characteristic two the multiplicity of the root 1 in `1+X^(b−a)` is exactly the greatest power of two dividing b−a. Thus the minimum is always **two sites per period**, and all minimizers are precisely the pairs in the same residue class modulo the least power of two ≥P−d.

Here d=110, P=128, P−d=18 and the pair spacing must be divisible by 32. There are 32 residue classes with four positions each, hence 192 pairs. Each repeats across 2,048 periods, giving exactly 4,096 differing raw parities.

## Consequence for certifying a raw seed

For any family of admissible raw completions in which two completions can differ only within fewer than 4,096 sites, exact row-110 equality forces the raw **parities** of those two completions to agree at every site. In particular, an independent local patch cannot erase individual parities simply by letting both parities occur: the parity has to be forced by the marks or by arithmetic constraints such as a prime wheel. A jointly coordinated change spread across all periods is a different kind of ambiguity. Relaxing the target to a binary lane and a height cap also does not impose this exact parity-fibre requirement.

```js
const P=128,d=110;
function fold(a){for(let t=0;t<d;t++)a=a.map((v,i)=>v^a[(i+1)%P]);return !a.some(Boolean);}
let count=0;
for(let i=0;i<P;i++)for(let j=i+1;j<P;j++){
 const v=new Uint8Array(P);v[i]=v[j]=1;
 const agrees=fold(v);if(agrees!==((j-i)%32===0))throw Error([i,j]);
 count+=+agrees;
}
if(count!==192||262144/P*2!==4096)throw Error(count);
```
