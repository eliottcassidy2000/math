# Located-erasure feedback on the shift-30 near-miss catalogue

A query tests one named physical offset for an extra prime. A positive observation immediately rejects; a located erasure is a third report symbol. No physical offset can be read twice. The decision must be justified by observing a positive, not by assuming the candidate belongs to the near-miss catalogue. The guarantee is conditional on one of the recorded hit patterns; outside that set, an all-negative terminal transcript is inconclusive.

The rows are the eleven independently [certified small starts](https://github.com/eliottcassidy2000/math/blob/89f419a0c882e5d4caf69bb517000101aef7e62f/research/gilbreath-shift-thirty-exact-eleven-twelve-endpoint-scan-300-billion.md), followed by the [first](https://github.com/eliottcassidy2000/math/blob/9e3cf9777651547418279ddbb135ae3fda03d115/research/gilbreath-shift-thirty-three-probe-near-miss-rejection.md) and [second](https://github.com/eliottcassidy2000/math/blob/0c690af8a3dad975f1d2be52d48c6f78aa6eb433/research/gilbreath-shift-thirty-thirteen-near-miss-rejection-frontier.md) reported high-start masks, then the [certified fourteen-extra tuple](https://github.com/eliottcassidy2000/math/blob/adb771068a14a828df4c69d10314e6bf6ca83072/research/gilbreath-shift-thirty-held-out-wheel-and-certified-fourteen-extra-tuple.md). The two high-start masks are used as reports, not complete certified lists.

| Rows retained | Perfect-report worst | One located erasure with feedback | Mean with no erasure among worst-case optimal policies |
|---:|---:|---:|---:|
| 11 | 3 | 4 | 17/11 |
| 12 | 3 | 5 | 21/12 |
| 13 | 4 | 5 | 24/13 |
| 14 | 4 | 6 | 29/14 |

For comparison, the linked fixed screens with one missing hit require six tests on the first eleven or twelve rows and seven on the first thirteen. The lower bounds and stopping means here use an *identified* erasure, not an unlocated false negative. If an adversary can conceal the error as an ordinary zero, the all-zero branch instead needs a literal double cover.

The fourteen-row nominal route is (184,180,28,16,64). If its first query is erased, switch to (4,28,40,64,204); later erasure repairs are listed in the replay. On clean input the successive unresolved row counts before those tests are 14,8,4,2,1, so the mean is 29/14. Requiring robustness extends the clean run to five tests in this optimal policy even though a clean-only four-probe bank exists.

## Exact reduction

Let U be the unresolved row set. A previously heard live zero hits no row in U, so it can be dropped from the no-reread exclusion list. The only previously spent physical offset that might matter is an erased one. For clean cover horizon k, compute the intersection D(U,k) of all physical offset sets covering U within k steps; return impossible if no such bank exists. This is a memoized recurrence: minimize only for feasibility; for each useful offset o, union {o} with the D of the remaining rows and intersect over feasible choices. Then an erasure at o and remaining horizon k can be repaired iff D(U,k) exists and does not contain o. This test distinguishes two different physical offsets even when their hit patterns coincide.

Before the erasure is seen, o must therefore pass the exclusion test at horizon k−1 and also admit an erasure-tolerant continuation on U minus its hit rows at horizon k−1. The positive branch stops. An irrelevant query hits no unresolved row, so cannot help worst-case or the clean mean. The dynamic program is exhaustive and exact. Its clean mean objective charges |U| before the next test.

Archive controls: the [common-start wheel frontier](https://github.com/eliottcassidy2000/math/blob/073fb772ca835fe52b9f6ffeca421e31ddee1b50/research/weil-gilbreath-shift-thirty-joint-wheel-cap79-and83.md) keeps an actual physical residue fixed when changing the horizon; the [located Eisenstein erasure](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3383c8ab80cf613f1bb2cbd087cb527ef9af45d5/sources/eisenstein-two-colour-located-erasure-feedback-budgets.md) distinguishes certifying a particular erased address from observing it; the [shared physical-edge recovery theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2c7c74bd88f1cece3558319bf55920b425a6ce2/concepts/cut-codes/shared-edge-erasure-two-batch-exact-bmatching.md) distinguishes unused resources from those already spent. Here the output requires an actual observed positive.

```js
const stock=[[4,264],[10,322],[12,8],[16,4096],[18,64],[24,512],[28,8288],[30,330],[36,544],[40,5153],[52,1024],[54,1024],[58,1408],[64,2178],[70,40],[78,3],[82,66],[84,4096],[88,1088],[94,4],[100,1056],[102,72],[108,8704],[112,1],[114,50],[120,5250],[136,512],[138,1164],[144,195],[150,4100],[154,16],[156,8448],[162,1025],[168,8193],[180,779],[184,1238],[190,2060],[192,1032],[204,564],[208,4],[210,8224],[220,7],[226,36],[228,1040],[232,1],[234,8704],[238,1026],[246,260],[250,18],[252,130],[256,560],[264,528],[268,96],[276,516],[280,4114],[288,4768],[294,18],[298,24],[304,4129],[312,1153],[316,256],[322,2048],[324,1698],[336,4116],[340,566],[346,20],[352,1],[354,513],[358,16],[360,1],[364,112],[366,20],[372,2],[376,272],[378,1052],[382,2048],[388,561],[390,140],[394,8],[396,256],[400,392],[402,128],[406,48],[408,129],[414,78],[418,73],[420,401],[424,3],[432,64],[442,64],[444,202],[448,768],[456,4],[466,4384],[472,2048],[480,5],[484,2052],[486,8224],[498,8464],[502,1025],[504,12],[508,1024],[514,659],[516,260],[520,76],[522,11],[528,512],[532,1024],[534,1056],[540,1280],[544,4618],[556,8208],[562,1096],[564,4136],[568,14],[570,2308],[576,4],[582,2],[586,784],[588,2048],[592,130],[598,1024],[600,4238],[604,1408],[606,512],[616,4],[618,256],[624,2177],[628,256],[630,512],[634,8200],[640,8704],[642,66],[646,512],[648,2369],[652,1026],[654,1024],[658,648],[660,8196],[666,16],[214,8192],[478,8192]];
function runLocated(A,n){
 const rows=A.map(([o,m],i)=>[o,m&((1<<n)-1),1n<<BigInt(i)]).filter(x=>x[1]);const pc=x=>x?1+pc(x&(x-1)):0;
 const memo=new Map(),mem=new Map();
 function req(U,k){if(!U)return 0n;if(!k)return null;const key=(k<<n)|U;if(memo.has(key))return memo.get(key);let ret=null;for(const [o,m,b] of rows){const V=U&~m;if(V===U)continue;const f=req(V,k-1);if(f===null)continue;const g=f|b;ret=ret===null?g:ret&g;if(ret===0n)break;}memo.set(key,ret);return ret;}
 function cover(U,k,bad){if(!U)return [];for(const [o,m,b] of rows){const V=U&~m;if(V===U||(b&bad)!==0n)continue;const r=req(V,k-1);if(r!==null&&(r&bad)===0n)return [o,...cover(V,k-1,bad)];}throw Error("cover no witness");}
 function go(U,k){if(!U)return {c:0,order:[],er:[],C:[]};if(k<2)return null;const F=req(U,k-1);if(F===null)return null;const key=(k<<n)|U;if(mem.has(key))return mem.get(key);let best=null;
 for(const [o,m,b] of rows){const V=U&~m;if(V===U||(b&F)!==0n)continue;const z=go(V,k-1);if(!z)continue;const q={c:pc(U)+z.c,order:[o,...z.order],er:[cover(U,k-1,b),...z.er],C:[pc(U),...z.C]};if(!best||best.c>q.c)best=q;}
 mem.set(key,best);return best;}
 const U=(1<<n)-1;let clean=1;while(req(U,clean)===null)clean++;
 for(let k=2;k<=8;k++){const q=go(U,k);if(q)return {n,clean,k,q,caches:[memo.size,mem.size]};}
}
const expected=[[11,3,4,17],[12,3,5,21],[13,4,5,24],[14,4,6,29]];
for(const [n,d,k,c] of expected){
 const out=runLocated(stock,n);
 if(out.clean!==d||out.k!==k||out.q.c!==c)throw Error(JSON.stringify(out));
 console.log(out);
}
```
