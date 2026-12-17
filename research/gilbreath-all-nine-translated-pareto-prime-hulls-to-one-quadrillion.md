# All nine reported Pareto placements fail before the unwanted-prime test

The [required/interior Pareto wheel census](https://github.com/eliottcassidy2000/math/blob/f760e755e3bde3857834a0abf09d0d0eb2ae9482/research/gilbreath-modular-alias-hulls-required-and-interior-pareto.md) gives nine candidate placements. The [previous exact sieve](https://github.com/eliottcassidy2000/math/blob/b9be9cc2829737a2dfc95d704a7fff750d83ad43/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md) tested 782, 1220, and 1292. Running the same exact required-site sieve on the six others gives:

| Hull | Wheel-31 classes | Starts after wheel 31 | Largest prime needed | Survivors |
|---:|---:|---:|---:|---:|
| 756 | 8800 | 43877040 | 739 | 0 |
| 776 | 10400 | 51854677 | 617 | 0 |
| 1242 | 2079 | 10365954 | 317 | 0 |
| 1254 | 2156 | 10749879 | 347 | 0 |
| 1286 | 768 | 3829274 | 251 | 0 |
| 1290 | 864 | 4307932 | 241 | 0 |

Thus **none of the nine reported Pareto placements occurs at an actual first prime start at most 10^15**, before checking whether other interior sites are composite. This includes Hardy's preferred width-13 hull 756, for which every candidate dies by prime 739. This does not exclude the dominated placements: finite-wheel dominance is a search priority, not a valid branch pruning rule for actual prime existence.

Replay using the exact `run` and `smallPrime` definitions in the [previous sieve](https://github.com/eliottcassidy2000/math/blob/b9be9cc2829737a2dfc95d704a7fff750d83ad43/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md):
```js
const T3=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,552,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1242],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,564,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1254],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,296,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1286],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,300,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1290]];
const Z3=T3.map(t=>run(t,1000000000000000n));
if(JSON.stringify(Z3)!==JSON.stringify([{"phases":8800,"tested":43877040,"max":739,"left":[]},{"phases":10400,"tested":51854677,"max":617,"left":[]},{"phases":2079,"tested":10365954,"max":317,"left":[]},{"phases":2156,"tested":10749879,"max":347,"left":[]},{"phases":768,"tested":3829274,"max":251,"left":[]},{"phases":864,"tested":4307932,"max":241,"left":[]}]))throw Error("Pareto census");
for(const t of T3)for(let n=1;n<=1000;n++)if(t.every(x=>smallPrime(n+x)))throw Error("small Pareto start");
```
