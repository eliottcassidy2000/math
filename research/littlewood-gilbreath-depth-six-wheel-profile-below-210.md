# Depth-six saturation below the first possible prime reset

For actual consecutive prime gaps below 210, the [depth-six gap-100 phase wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/55d4952f42f691abfbfbde1232e98ae43b2bf05d/abstract-concepts/gilbreath-depth-six-gap100-full-phase-wheel-cap.md) extends to the entire cap range. Two new thresholds occur: at cap 108 the longest admissible tape rises from 17 to 22 gaps, and at cap 150 it rises to 27. It stays at 27 until cap 210, where homogeneous resets are no longer excluded by the anchor primorial.

| Minimum cap | Longest wheel-admissible prefix, in gaps |
| ---: | ---: |
| 4 | 5 |
| 6 | 6 |
| 12 | 11 |
| 18 | 12 |
| 24 | 17 |
| 108 | 22 |
| 150 | 27 |

These are upper bounds for actual saturated runs starting above 29, with d=6 and the saturated-window count given by subtracting six (or zero if fewer than seven gaps). For the top plateau one needs only primes through 13 for the exclusion, so the 21-window upper bound there holds for starts above 13. The only 27-gap survivors use (60,150), with masks 29 and 197, low bit first. Both survive all prime tests, and cannot be checked merely by projecting onto the period sum.

## Certificate and no finite congruence obstruction to consecutive realization

Six equal gaps would be a seven-prime progression and require a common gap divisible by 210; it is unavailable. The overlap fixes the two heights, and the depth-six XOR equation forces period eight whenever enough gaps are present. To exclude any prefix of 28 or more gaps, both even and odd XOR constraints on the first eight positions are already necessary. Very short prefixes of at most six gaps have no positive-range depth-six window; the first two lines of the table describe only prefixes of a legal period mask, not additional statements about arbitrary very short prime-gap tapes. For every other claimed upper bound at least seven gaps must be considered. At seven gaps only the even XOR equation is read, so if testing an exclusion at that length one must allow either value for the as-yet-unread eighth bit. Such an extension always exists and is captured by the mask search.

```js
const W=[3,5,7,11,13,17,19,23,29];
let top=0, records=[], witnesses=[];
for(let v=4;v<=208;v+=2) {
  let best=0, hits=[];
  for(let u=2;u<v;u+=2) for(let b=0;b<256;b++) {
    const bit=i=>(b>>(i&7))&1;
    if(![0,1].every(i=>bit(i)^bit(i+2)^bit(i+4)^bit(i+6))) continue;
    let seen=W.map(()=>1), n=0, g=0;
    for(;g<28;g++) {
      n+=bit(g)?v:u;
      W.forEach((p,j)=>seen[j]|=1<<(n%p));
      if(W.some((p,j)=>seen[j]===(1<<p)-1)) break;
    }
    if(g>best) { best=g; hits=[]; }
    if(g===best) hits.push([u,v,b]);
  }
  if(best>top) { top=best; records.push([v,best]); witnesses=hits; }
  else if(best===top) witnesses.push(...hits);
}
if(JSON.stringify(records)!=="[[4,5],[6,6],[12,11],[18,12],[24,17],[108,22],[150,27]]" ||
   JSON.stringify(witnesses)!=="[[60,150,29],[60,150,197]]") throw Error("mismatch");
```

The loop can stop at 28 because zero survivals of that length suffice to exclude all longer prefixes. Rerunning just the top test with W=[3,5,7,11,13] gives the same 27 upper bound and the same two survivors. All primes above 28 are automatically harmless on a list of 28 prime sites.

The surviving tapes are also compatible with *forcing every intervening non-site composite*. Let F be the set of the specified prefix sums, and for each intermediate offset b not in F choose a distinct prime greater than the full span. Impose n≡−b mod that prime. The CRT progression leaves all specified n+f nonzero at those new primes because 0<|f−b| is less than the prime. At every other prime the transformed endpoint forms preserve their original admissibility. Consequently Dickson’s conjecture for admissible linear forms in one variable would realize each surviving tape infinitely often as actual consecutive-prime gaps. Unconditionally this establishes that no finite wheel obstruction, even one requiring all skipped offsets to be composite, can close the remaining gap. No prime realization is asserted.
