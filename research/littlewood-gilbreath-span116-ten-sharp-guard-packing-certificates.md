# Sharp composite-guard counts at all ten actual span-116 witnesses

I computed the cheapest divisor certificate at each of the ten certified [consecutive-prime span-116 starts](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md) through endpoint 10^14. Here a guard is a prime divisor chosen to certify every unlisted value it divides. The minimum *number* of distinct primes and the minimum possible *largest* prime answer different questions.

| Start | Odd values only | All missing values | Least possible largest prime |
|---:|---:|---:|---:|
| 16,826,490,626,111 | 17 | 18 | 275,719 |
| 19,095,913,054,601 | 16 | 17 | 4,182,103 |
| 23,140,858,919,561 | 16 | 17 | 1,261,489 |
| 27,622,862,557,001 | 15 | 16 | 56,711 |
| 37,731,534,065,831 | 16 | 17 | 100,801 |
| 40,155,994,030,331 | 16 | 17 | 1,375,243 |
| 41,504,695,464,041 | 16 | 17 | 309,107 |
| 42,409,612,853,081 | 17 | 18 | 121,321 |
| 48,366,667,156,421 | 17 | 18 | 365,641 |
| 51,859,201,762,751 | 16 | 17 | 417,379 |

The earliest start needs 18 guards, but the fourth start needs only 16, and also has the smallest required cutoff of these ten phases, 56711. Even there, small preblocking wheels would miss the start.

No solver is needed to verify optimality. At every start, the certificate gives as many pairwise coprime omitted values as primes in its cover. Each proper factor can cover at most one of the packed values. That is an integral packing/cover equality, just as for the [span-106 witness](https://github.com/eliottcassidy2000/math/blob/06af8ce7db0592e9aaa9407f1d6ed94ac0be9fe5/research/littlewood-gilbreath-span106-guard-packing-and-all-phase-height.md), although these are different incidence matrices. All but one packed value are odd; the remaining value is covered by 2. This certifies both the odd-only and the full costs. The minimum largest prime is the maximum of the smallest prime divisor over all omitted values, since choosing those divisors always gives a valid cover. This is not a comparison of hypothetical phases or a global minimum over unknown higher starts.

```js
const Vs=[[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116]];
const data=[{"n":16826490626111,"id":1,"pack":[2,8,12,14,20,22,26,36,38,42,62,80,90,96,98,102,108,5],"guards":[2,3,5,7,11,13,17,19,23,29,97,199,1097,8431,1249,71,275719,1873],"m":275719},{"n":19095913054601,"id":1,"pack":[8,10,12,14,20,26,30,32,36,38,42,62,68,80,96,102,5],"guards":[2,3,5,7,11,13,19,23,29,4182103,67,233,7963,71353,41,10559,9241],"m":4182103},{"n":23140858919561,"id":1,"pack":[8,10,12,14,20,26,30,32,36,38,42,62,90,96,102,108,3],"guards":[2,3,5,7,11,13,17,19,31,433,1261489,439,47,223,243167,3533,59],"m":1261489},{"n":27622862557001,"id":2,"pack":[2,8,10,12,20,24,26,38,42,48,62,80,92,96,98,5],"guards":[2,3,5,7,11,13,31,41,43,52289,56711,47,2081,3581,379,53],"m":56711},{"n":37731534065831,"id":0,"pack":[6,8,14,16,18,20,26,30,32,36,38,42,68,78,86,102,11],"guards":[2,3,5,7,11,13,17,19,41,73,193,36493,100801,8431,1381,1319,1783],"m":100801},{"n":40155994030331,"id":0,"pack":[6,8,14,18,20,22,26,32,36,38,42,78,86,90,98,102,5],"guards":[2,3,5,7,11,13,17,23,31,37,79,59,1375243,1009,47,13859,241],"m":1375243},{"n":41504695464041,"id":2,"pack":[2,8,10,12,14,20,26,36,38,42,62,68,80,90,98,102,3],"guards":[2,3,5,7,11,17,23,309107,61,967,359,443,37,71,83,1231,67],"m":309107},{"n":42409612853081,"id":1,"pack":[2,8,12,20,22,24,26,32,36,38,42,62,68,80,90,102,108,3],"guards":[2,3,5,7,11,13,19,23,29,31,43,2269,281,62687,13171,59,9109,121321],"m":121321},{"n":48366667156421,"id":1,"pack":[8,12,20,22,26,30,32,36,38,42,54,68,80,96,98,102,108,3],"guards":[2,3,5,7,11,13,17,23,29,31,53,365641,139,43,1423,2833,3067,2963],"m":365641},{"n":51859201762751,"id":1,"pack":[8,10,12,14,20,26,30,32,36,38,42,62,68,80,96,102,11],"guards":[2,3,5,7,11,13,23,29,31,257,59,8719,165443,417379,61,127,67],"m":417379}];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function least(x){if(x%2===0)return 2;for(let p=3;p*p<=x;p+=2)if(x%p===0)return p;return x;}
for(const {n,id,pack,guards,m}of data){
 const H=Array.from({length:117},(_,i)=>i).filter(h=>!Vs[id].includes(h));
 if(pack.length!==guards.length||pack.some(h=>!H.includes(h))||new Set(guards).size!==guards.length||guards.some(p=>least(p)!==p))throw Error("invalid proof");
 for(let i=0;i<pack.length;i++)for(let j=0;j<i;j++)if(gcd(n+pack[i],n+pack[j])!==1)throw Error("packing");
 if(H.some(h=>!guards.some(p=>n+h>p&&(n+h)%p===0)))throw Error("cover");
 if(Math.max(...H.map(h=>least(n+h)))!==m)throw Error("cutoff");
}
```
