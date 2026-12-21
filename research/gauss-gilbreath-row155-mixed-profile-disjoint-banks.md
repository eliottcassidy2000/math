# Row 155: 13 disjoint uniform banks by mixing cut profiles

The [nine-copy relabeling construction](gauss-gilbreath-row155-nine-disjoint-banks-and-punctures.md) uses up the scarce nine-cut orbit. Lagrange independently obtained the same upper bound for relabelings of the Cauchy template. The upper bound is exact for that method, not for mixed templates. Here are **4 additional disjoint blocks** beyond those nine. Altogether there are **988 different logical XORs**, with pair distance **520** on the same 20 words.

## How to escape the orbit restriction

A state is a distinct balanced 76-cut bank, with its entire pair-distance table fixed. Use [Cauchy's affine four-column trades](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md) to move between states. In a four-mask rectangle a⊕b⊕c⊕d=0, use the product of two prescribed difference-bit tests as the selector. Allow it only when its 20-point truth table, normalized at word 0, agrees with one of the 15-bit linear masks. The local four-column reflection preserves the row Gram matrix. A trade is rejected if it repeats a mask inside the current block.

Keep the union of previously packed blocks fixed and minimize how many masks the current block shares with that union. Use randomized rectangle moves with occasional uphill steps, then freeze a block at zero overlap. This changes the **orbit profile** rather than just transporting a template. Search details play no role in the certificate: the displayed lists are checked pointwise. No optimality claim for the number of mixed blocks is made. This is a finite read bank, not a proof of prime renewal.

The same punctures of the first bank extend exact repetition-free optima at distances 37–40 modulo 40 through 517, 518, 519, 520. In particular deleting one mask leaves **987 reads correcting 259 lies**, optimal by the parity-corrected pair-distance bound.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400], B=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const permutations=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[0,15,5,2,3,4,19,9,8,7,10,1,17,14,13,12,16,11,18,6],[8,15,2,3,4,5,13,7,0,9,19,17,12,6,18,11,16,1,10,14],[0,17,5,4,2,3,6,9,8,7,13,15,12,10,14,1,11,16,19,18],[0,17,4,2,5,3,19,9,8,7,14,16,12,13,10,1,11,15,6,18],[8,15,2,4,3,5,13,7,0,9,19,12,11,18,6,16,17,1,14,10],[8,16,5,3,4,2,10,9,0,7,18,11,1,19,6,15,17,12,13,14],[0,16,2,5,4,3,6,9,8,7,10,17,15,14,13,12,11,1,19,18],[8,11,5,4,2,3,13,7,0,9,18,17,12,6,19,15,16,1,14,10]];
const extra=[[7143,27530,30296,18921,11791,18852,26733,15145,19702,19787,20067,15600,14673,23130,16228,21557,17721,29142,12947,7878,20645,25337,6571,32010,8925,7800,31901,25842,2775,5915,31006,4980,7833,20348,26592,12527,15809,14242,21708,15405,27218,23444,21381,31270,1231,21178,3506,382,4040,25399,10220,18905,26670,14691,9502,12411,5534,6972,10418,2645,11452,21827,20247,30020,1583,31893,9559,28291,20987,22186,10161,26417,25485,22119,9166,29256],[18218,17957,25678,26873,2227,9908,6484,12006,21902,13517,29480,17912,29889,19766,16289,1885,9658,30735,27972,25171,9070,16208,27526,20924,17373,22241,10876,3278,28128,5682,15399,29420,26515,6987,12709,13593,2685,24138,12847,8531,21718,12693,15729,4222,15758,19643,9916,24089,1903,21879,31864,6866,24344,19412,11162,29590,29394,18917,22696,7080,27189,30838,7117,3231,22823,30237,26939,4603,24907,7831,21219,2019,20229,11465,27275,16226],[21305,10958,5501,7914,19742,14414,27041,22884,11825,3125,25941,22257,24136,19625,1263,28734,25794,30176,6051,23354,19175,25307,12957,25035,10216,9782,2969,30349,20055,9082,16204,19835,12133,13611,31122,24016,956,16038,5332,30229,14669,29286,28442,23596,4350,15312,27171,10329,24456,6614,20803,431,16261,22781,11000,3510,13715,26044,7011,15387,17229,18136,1991,25998,29476,30871,29803,5715,11634,21170,14505,19335,25460,4895,19982,26869],[9342,19762,17742,25816,22771,19161,4847,7595,26917,926,28183,5575,29580,10809,30851,18868,1239,26794,2779,16813,24472,29158,30369,21061,25335,15332,20861,22068,19086,20330,8367,25558,23811,7451,11677,24134,28055,16014,11089,5372,25434,26179,6616,22653,18152,20193,12068,23095,8013,13129,14256,15438,15018,14450,3525,1974,32284,31020,4066,9263,30066,2932,29018,13845,14305,5690,26521,11115,14548,4915,12691,21263,11389,21689,31936,25961]];
const par=x=>{let z=0;while(x){x&=x-1;z^=1;}return z;};
const unit=Array.from({length:15},(_,i)=>C.indexOf(1<<i));
const pairs=C.flatMap((x,i)=>C.slice(0,i).map(y=>x^y));
const all=permutations.map(pi=>B.map(m=>{
 const z=par(C[pi[0]]&m);
 const u=unit.reduce((s,j,i)=>s|((z^par(C[pi[j]]&m))<<i),0);
 if(C.some((x,j)=>par(x&u)!==(par(C[pi[j]]&m)^z)))throw Error("pullback");
 return u;
})).concat(extra);
const masks=all.flat();
if(all.length!==13||new Set(masks).size!==988)throw Error("distinctness");
for(const b of all){
 if(b.length!==76||b.some(m=>C.reduce((s,x)=>s+par(m&x),0)!==10))throw Error("balance");
 if(pairs.some(x=>b.reduce((s,m)=>s+par(m&x),0)!==40))throw Error("distance");
}
console.log(all.length,masks.length,40*all.length);
```
