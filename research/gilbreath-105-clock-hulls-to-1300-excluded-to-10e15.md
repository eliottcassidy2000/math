# All 68 translated 105-clock failures within hull 1300 are excluded through starts of 10^15

The [105-clock translation defect](https://github.com/eliottcassidy2000/math/blob/bfb944053a1787c10e6635287dfd14c7ed391563/research/gilbreath-translated-gap-nine-105-clock-sharp-hull-912.md) has shortest wheel hull 912. Extend its exhaustive placement search to hull 1300. Exactly three marked translations survive; they have loop value 117, with shifts 750, 510 and 720. There are respectively 25, 19 and 24 terminal choices, whose minimum hulls are 1152, 912 and 1134. These 68 placements reduce to three prefix tests by dropping the two final desired points. All three prefixes fail for starts at most 10^15, so for those translations no common or independent terminal gap at any length can rescue the starts.

| Shift | First window | 31-wheel classes | Starts screened | Survivors through 1000 |
|---:|---|---:|---:|---:|
|750|depth 8|21600|107698191|2|
|510|depth 6|34560|172317100|4|
|720|depth 6|5760|28719513|0|

Six exact factors at retained sites finish the proof. This excludes actual consecutive realizations in the finite range; longer hulls with new cores, later starts, and Gilbreath itself remain open.

Replay: modify the 912 note's second replay to use hull cap 1300 (including all occurrences of the bound), check the three classes above instead of the single witness, and run the [integer sieve](https://github.com/eliottcassidy2000/math/blob/240b00f78229b742c8fc148e01b28c8c3a3dfd28/research/gilbreath-minimal-modular-alias-hulls-excluded-to-ten-quadrillion.md) on the three prefix lists:

```js
const T=[[0,2,6,14,30,50,66,86,102,336,356,372,392,750,752,756,764,780,800,816,1050,1070,1086,1106,1122,1142],[0,2,6,14,30,50,66,300,320,336,356,372,392,510,512,516,524,540,560,576,596,612,846,866,882,902],[0,2,6,14,30,50,66,300,320,336,356,372,392,720,722,726,734,750,770,786,806,822,1056,1076,1092,1112]], E=[{"phases":21600,"tested":107698191,"max":947,"left":["204912706487477","923496205560917"]},{"phases":34560,"tested":172317100,"max":907,"left":["987840390966677","741905436271247","393393556645337","101219187692717"]},{"phases":5760,"tested":28719513,"max":691,"left":[]}], F=[[0,"204912706487477",1086,1033],[0,"923496205560917",1070,1847],[1,"987840390966677",524,1013],[1,"741905436271247",372,1151],[1,"393393556645337",846,1499],[1,"101219187692717",882,1429]];
const R=T.map(t=>run(t,10n**15n));if(JSON.stringify(R)!==JSON.stringify(E))throw Error("sieve");
for(const [i,r] of R.entries())for(const n of r.left){
 const c=F.find(([j,m])=>i===j&&n===m);
 if(!c||!T[i].includes(c[2])||(BigInt(n)+BigInt(c[2]))%BigInt(c[3])!==0n)throw Error("factor");
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const t of T)for(let n=1;n<=1000;n++)if(t.every(s=>prime(n+s)))throw Error("small start");
```
