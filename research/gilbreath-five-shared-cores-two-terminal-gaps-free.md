# The last two half-gaps can both be free on the five audited translations

The [five-core exclusion](https://github.com/eliottcassidy2000/math/blob/d3fd945b976426d9e308f2ea2701801b98e62b5c/research/gilbreath-all-32-bounded-hull-placements-shared-prefix-sieve.md) drops the terminal desired prime from each of the two windows. Drop one more desired prime from **each** window. The shortened cores still cannot have all their sites prime through starts of 10^15. This frees the last two half-gaps of each window *independently*: they do not need to agree, or preserve the original four-/five-gram report. The five loop/orientation/shift classes themselves remain fixed. The arithmetic exclusion only uses earlier positions, hence applies to arbitrary continuations past each shortened core.

| Width, loop, shift, reversed | 31# classes | Starts screened | Survivors through prime 1000 |
|---|---:|---:|---:|
|13, 61, 480, false|7392|36856720|4|
|13, 61, 510, true|15400|76784820|7|
|15, 47, 930, false|1800|8974843|0|
|15, 47, 990, false|960|4786593|0|
|15, 182, 690, true|4160|20741868|0|

All eleven residual start/core pairs are defeated by a composite in the shorter core, with an explicit factor at most 2371. This does not exclude any longer or shorter translated class with a different core.

Replay: use `run` and the associated `primes` from the [original sieve](https://github.com/eliottcassidy2000/math/blob/b9be9cc2829737a2dfc95d704a7fff750d83ad43/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md).

```js
const T=[[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704],[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232]];
const Z=[{"phases":7392,"tested":36856720,"max":937,"left":["916958836459577","768803923863887","916303659667307","450909556756427"]},{"phases":15400,"tested":76784820,"max":997,"left":["665088198507827","40981089762707","740937599535227","303392822425787","642987281960117","699778805709077","163228539106727"]},{"phases":1800,"tested":8974843,"max":677,"left":[]},{"phases":960,"tested":4786593,"max":709,"left":[]},{"phases":4160,"tested":20741868,"max":647,"left":[]}];
const F=[[0,"916958836459577",6,1019],[0,"768803923863887",90,1039],[0,"916303659667307",510,1151],[0,"450909556756427",480,1487],[1,"665088198507827",216,1039],[1,"40981089762707",576,1277],[1,"740937599535227",726,2083],[1,"303392822425787",726,1031],[1,"642987281960117",572,1297],[1,"699778805709077",0,2371],[1,"163228539106727",516,1013]];
const R=T.map(t=>run(t,10n**15n));
if(JSON.stringify(R)!==JSON.stringify(Z))throw Error("sieve");
for(const [i,r] of R.entries())for(const s of r.left){
 const mark=F.find(([j,n])=>i===j&&s===n);if(!mark)throw Error("mark");
 const [, , h,p]=mark,N=BigInt(s)+BigInt(h);
 if(!T[i].includes(h)||N<=BigInt(p)||N%BigInt(p)!==0n)throw Error("factor");
}
function small(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const t of T)for(let s=1;s<=1000;s++)if(t.every(h=>small(s+h)))throw Error("small");
```
