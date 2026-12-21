# Both missing outer pulses on nine consecutive primes

[Cauchy's billion-range census](https://github.com/eliottcassidy2000/math/blob/2a638ff34cec6a078f8ec33bbc4c266a1fc83bc4/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md) identifies six of the eight possible nonzero rows for the nine-site unit-spacing, one-missing-cell tensor. The two outermost supports now have unconditional consecutive-prime witnesses above that range:

| Seam | Prime start | Offsets of all primes up to start+94 | First half-gap row | Third half-offset row |
|---|---:|---|---|---|
| left | 2271010117 | 0, 12, 22, 36, 46, 60, 70, 84, 94 | 6,5,7,5,7,5,7,5 | 100000 |
| right | 1653126499 | 0, 10, 24, 34, 48, 58, 72, 82, 94 | 5,7,5,7,5,7,5,6 | 000001 |

For the left window the second row is 1,2,2,2,2,2,2; for the right window it is the reverse. The prime windows are exact reversals at the level of their gaps, not a reflection claim about the set of primes.

## Why drift 6 was the first one worth testing

Write the half-offsets as T i+ε(b_i−b_0), with b_i=(i mod 2) XOR 1[i>r], i=0,…,8 and r=0 or 7. This is the marked chart in [Lagrange's prime-cutoff calculation](https://github.com/eliottcassidy2000/math/blob/0e30718ec7cbf9b7a2ad7635539c9412c43f076b/research/lagrange-gilbreath-one-seam-exact-forced-prime-cutoff.md). Modulo 3 it forces 3|T once the first prime exceeds 3. For T=3, both signs at both ends fill every class mod 5, so no such block begins above 5. At T=6 only ε=−1 avoids that obstruction, on either end. The two verified windows therefore attain the *minimum possible positive slope* above 5 for their two seam types. This is a claim about slope, not about the smallest possible prime starts.

## Exact replay

The final check does not rely on the sieve used to find the candidates:

```js
const cases=[
 [2271010117, [0,12,22,36,46,60,70,84,94], "100000"],
 [1653126499, [0,10,24,34,48,58,72,82,94], "000001"],
];
function prime(n) {
 if (n < 2) return false;
 for(let d=2; d*d<=n; d++) if(n%d===0) return false;
 return true;
}
for(const [n,want,row] of cases){
 const have=Array.from({length:95},(_,i)=>i).filter(i=>prime(n+i));
 if(String(have)!==String(want)) throw Error("prime adjacency");
 let a=have.map(x=>x/2);
 for(let r=0;r<3;r++) a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a.join("")!==row) throw Error("wrong row");
}
```

Together with the six published rows, all eight nonzero outputs of the nine-site one-hole unit-spacing carrier occur. This does not extend the realization claim to arbitrary widths and does not address the leading row from prime 2.
