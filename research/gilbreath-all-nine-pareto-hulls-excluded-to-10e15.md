# All nine Pareto hulls excluded through 10^15

The [wanted/interior Pareto census](https://github.com/eliottcassidy2000/math/blob/f760e755e3bde3857834a0abf09d0d0eb2ae9482/research/gilbreath-modular-alias-hulls-required-and-interior-pareto.md) gives nine non-dominated translated hulls within the stated caps. The [existing finite search](https://github.com/eliottcassidy2000/math/blob/b9be9cc2829737a2dfc95d704a7fff750d83ad43/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md) excluded three of those nine through starts of 10^15: 782 and 1292 directly and 1220 through its larger 10^16 range. Here are the remaining six. In each case the required sites already fail to be all prime; the interior composite requirement is unnecessary.

| Hull | 31# phases | Starts screened above 31 | Last prime needed | Survivors |
|---:|---:|---:|---:|---:|
|756|8800|43877040|739|0|
|776|10400|51854677|617|0|
|1286|768|3829274|251|0|
|1290|864|4307932|241|0|
|1242|2079|10365954|317|0|
|1254|2156|10749879|347|0|

The six sweeps screened **124,984,756** starts after the through-31 wheel, with multiplicity across hulls. All were removed by primes up through 739. Starts at most 1000 were also checked by trial division, covering cases when a wheel prime itself could be a wanted site.

## Replay

Use `primes` and `run` from the linked existing search and add:

```js
const H=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,296,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1286],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,300,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266,1290],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,552,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1242],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,564,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1254]];
const expected=[{"phases":8800,"tested":43877040,"max":739,"left":[]},{"phases":10400,"tested":51854677,"max":617,"left":[]},{"phases":768,"tested":3829274,"max":251,"left":[]},{"phases":864,"tested":4307932,"max":241,"left":[]},{"phases":2079,"tested":10365954,"max":317,"left":[]},{"phases":2156,"tested":10749879,"max":347,"left":[]}];
if(JSON.stringify(H.map(t=>run(t,1000000000000000n)))!==JSON.stringify(expected))throw Error("sieve");
function exact(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const t of H)for(let n=1;n<=1000;n++)if(t.every(x=>exact(n+x)))throw Error("small start");
```
