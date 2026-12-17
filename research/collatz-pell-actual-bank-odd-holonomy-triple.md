# Odd CRT holonomy occurs on three actual Pell square clocks

The [signed CRT criterion](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md) exhibited an abstract obstruction. Here it already occurs among independently supplied square values at three actual primes in the verifier bank. This uses the raw clocks before shared-lane or tape-specific marks; it does not extend the inverse-length exclusion.

Write y_e for the √6 coefficient of (1+√6)(5+2√6)^e.

| Prime | Square period | Reflection center | Report y_e² mod p | All exponent labels, in order |
|---:|---:|---:|---:|---:|
| 41 | 21 | 15 | 21 | 19,17 |
| 449 | 225 | 9 | 57 | 13,221 |
| 14629 | 7315 | 3459 | 12393 | 26,3433 |

The pairwise period overlaps are 3,5,7. At 3 the first two lists both reduce to (1,2). At 5 the second and third give (3,1) and (1,3). At 7 the first and third both give (5,3). Thus every pair of reports is compatible, in two ways, but a common exponent requires equal, crossed, equal around one triangle, an impossibility. This is the [Neményi loop obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/nemenyi-pentagon-global-pressure-and-scale-monodromy.md) in actual arithmetic labels.

To construct it, use the [exact reflection](https://github.com/eliottcassidy2000/math/blob/694c93693e62b9fc2b2fb010b818144d0fe58d89/research/collatz-pell-square-reflection-quotient-linked-fibres.md): on each odd clock with center b, choose an exponent at offset +1 from b/2 on both of its overlap primes, except at one deliberately crossed overlap use −1. The centers agree on each overlap here, so the same two residues occur on either side. CRT constructs one exponent, and the reflection supplies its companion.

The replay advances by U and stops at ±S, the first positive e with U^(2e)=1 in these fields or split norm-one groups. By the square-period theorem this checks every label.

```js
const reports=[[41,21,21,[17,19]],[449,225,57,[13,221]],[14629,7315,12393,[26,3433]]];
for(const [p,D,r,want] of reports){
  let x=1,y=1,e=0;const got=[];
  do {
    if(y*y%p===r)got.push(e);
    const a=(5*x+12*y)%p;y=(2*x+5*y)%p;x=a;
    e++;
  }while(!((x===1&&y===1)||(x===p-1&&y===p-1)));
  if(e!==D||String(got)!==String(want))throw Error([p,e,got]);
}
```
