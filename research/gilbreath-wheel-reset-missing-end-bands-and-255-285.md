# Two missing end bands strengthen the phase-uniform wheel reset bound

[The initial centered-fiber bound](https://github.com/eliottcassidy2000/math/blob/0c95bcab587ec4e082cb7014f9c4d41d0a65c6b2/research/gilbreath-wheel-phase-uniform-reset-lower-budget.md) was also obtained independently in [Euclid's edit-tradeoff note and exact scan through 101](https://github.com/eliottcassidy2000/math/blob/f552b8238d01432275d2d2edaa0129710583d393/research/gilbreath-wheel-shortest-reset-and-edit-tradeoff.md). Keeping the missing values near *both* ends of that fiber sharpens it further.

**For odd D≥11**, phase-uniform surjectivity in L steps needs
```
floor(L²/4) ≥ D + ceil(sqrt(D−2)).
```

In the centered entrance write W=floor(L²/4); for W≥2D−2 the claim holds. Otherwise, as in the initial argument, h=W−D+1 must have a full second-coordinate fiber, and h≥ceil(sqrt(D−1))≥4. Each toggle pattern of total weight h either uses a single nonzero weight h (giving quadratic increment ±h²), or has sum of squared weights at most (h−1)²+1 by convexity. This last bound applies to the absolute value of its signed quadratic increment too. The rescaled quadratic coordinate y=(increment+h²)/2 therefore misses both intervals [1,h−2] and [h²−h+2,h²−1] in [0,h²]. Multiplication by 2 and translation are bijective modulo D, so missing a residue of y disproves the reset.

Set Q=h²−D, and suppose Q≤2h−4. We have D>Q since h≥4 and h²>4h−8. If Q≤h−3, choose x=h−2: its only representative in [0,h²] is x itself, in the bottom gap. Otherwise take x=min(h−2,Q−1). Then 1≤x≤h−2 and Q−h+2≤x≤Q−1, placing x+D in the top gap. These are its only two possible representatives, since x<D and Q<D. This rules out Q≤2h−4, hence h²−D≥2h−3, which gives the claimed bound.

## Exact phase scans on the two large composite wheels

| D | quickest phase | worst phase | number of worst phases | first worst phase s |
|---:|---:|---:|---:|---:|
| 15 | 10 | 12 | 6 | 5 |
| 19 | 11 | 12 | 11 | 8 |
| 29 | 12 | 14 | 9 | 16 |
| 57 | 15 | 18 | 7 | 45 |
| 89 | 16 | 22 | 5 | 76 |
| 255 | 21 | 35 | 4 | 236 |
| 285 | 22 | 37 | 4 | 265 |

Here s means the first clock value is s+1. Thus the uniform lengths are **35 for 255** and **37 for 285**. They are just two steps above their analytic lower bounds (33 and 35 respectively), while some entrance phases need only 21 or 22. This measures steering freedom, not primality or defect count along the shortest steering path. The computation enumerates exact subsets by the two endpoint residues through sequential bitset updates. Once a bank covers all endpoints, skipping the next additional position preserves coverage.

```js
const wheels=[15,19,29,57,89,255,285];
for (const D of wheels) {
  const mask=(1n<<BigInt(D))-1n, lengths=[];
  for (let s=0;s<D;s++) {
    let a=Array(D).fill(0n); a[0]=1n;
    for(let L=1;L<=D;L++) {
      const t=(s+L)%D, k=BigInt(t*t%D);
      const b=a.slice();
      for(let i=0;i<D;i++) {
        const z=a[i];
        b[(i+t)%D]|=((z<<k)&mask)|(z>>(BigInt(D)-k));
      }
      a=b;
      if(a.every(z=>z===mask)){lengths.push(L);break;}
    }
  }
  if(lengths.length!==D) throw new Error('not covered at '+D);
  const min=Math.min(...lengths), max=Math.max(...lengths);
  console.log(D,min,max,lengths.filter(v=>v===max).length,lengths.indexOf(max));
}
```
