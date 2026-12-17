# Five shared prime prefixes exclude all 32 bounded modular-alias placements

The [sharp hull census](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) gives 18 admissible placements of the width-13 mod-5 alias at hull length ≤800 and 14 of the width-15 mod-15 alias at hull length ≤1300. Previous sieves tested the nine [Pareto placements](https://github.com/eliottcassidy2000/math/blob/c7684bb780cc265c5d0000977733498382aad7f7/research/gilbreath-all-nine-pareto-hulls-excluded-to-10e15.md), not the dominated ones. **All 32 placements now fail to occur for starts at most 10^15**, before testing for unwanted interior primes.

Instead of running 32 independent sieves, remove the final required point in each window. This erases only the common terminal gap parameter. The remaining required sites form only five distinct translated cores. They have the following complete sieve totals:

| Width | Loop value | Shift | Reversed? | Placements within cap | Starts after wheel 31 | Survivors through prime 1000 |
|---:|---:|---:|---|---:|---:|---:|
| 13 | 61 | 480 | no | 11 | 26326227 | 2 |
| 13 | 61 | 510 | yes | 7 | 64818354 | 1 |
| 15 | 47 | 930 | no | 7 | 2692455 | 0 |
| 15 | 47 | 990 | no | 2 | 4786593 | 0 |
| 15 | 182 | 690 | yes | 5 | 13821270 | 0 |

All three survivors have an explicit composite in the shared core:
     
    916958836459577 + 6   = 1019 × 899861468557
    768803923863887 + 90  = 1039 × 739946028743
    163228539106727 + 516 = 1013 × 161133799711.

Thus not a single terminal-gap choice can rescue any of these five loop/orientation/shift classes over the search range, even outside the two stated hull caps. The caps are used only to assert completeness of the five classes. Other translations, larger starts, and the actual prime-2 wall remain open.

## Replay

1. Run the pinned sharp hull census through the exact new caps (replace its two calls to `small` by `small(4,800);small(5,1300);`). This directly excludes any exceptional first start ≤31, without assuming its tape lies in the parametrized families.
2. Group the resulting tuples by (k,loop variable,reversed,shift). Each group has the member count shown above. Drop the last point in both offset lists and deduplicate the translated union; the five cores are:

```js
const T4=[[0,2,6,14,30,62,66,74,90,212,216,224,240,480,482,486,494,510,632,636,644,660,692,696,704,720],[0,2,6,14,30,152,156,164,180,212,216,224,240,510,512,516,524,540,572,576,584,600,722,726,734,750],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202,1206],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236]];
```

3. With `run` and `smallPrime` from the [previous integer-only sieve](https://github.com/eliottcassidy2000/math/blob/b9be9cc2829737a2dfc95d704a7fff750d83ad43/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md), check:

```js
const R4=T4.map(t=>run(t,1000000000000000n));
if(JSON.stringify(R4)!==JSON.stringify([{"phases":5280,"tested":26326227,"max":883,"left":["916958836459577","768803923863887"]},{"phases":13000,"tested":64818354,"max":997,"left":["163228539106727"]},{"phases":540,"tested":2692455,"max":677,"left":[]},{"phases":960,"tested":4786593,"max":293,"left":[]},{"phases":2772,"tested":13821270,"max":523,"left":[]}]))throw Error("core census");
const F4=[[0,"916958836459577",6n,1019n,899861468557n],
 [0,"768803923863887",90n,1039n,739946028743n],
 [1,"163228539106727",516n,1013n,161133799711n]];
for(const [j,s,t,p,q] of F4)if(!R4[j].left.includes(s)||!T4[j].includes(Number(t))||BigInt(s)+t!==p*q)throw Error("factor");
for(const t of T4)for(let n=1;n<=1000;n++)if(t.every(x=>smallPrime(n+x)))throw Error("small core");
```

This is the useful transfer from decoding to actual arithmetic: only retain the marks that can still affect the predicate. Terminal-gap labels are indispensable to describe the intended records, but once a shared prefix already has a composite required site, every extension loses together.
