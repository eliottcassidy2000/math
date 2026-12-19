# The lowest-cap five-block packings can have a 21-hole roughness cube

This follows the [nearest placement's two 17-hole cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/73a48a2f5acf9d6b34e658ca8915286addd5aca4/concepts/local-update-global-read/gilbreath-nearest-five-two-roughness-cubes.md) over the entire [82-placement census](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md). The dimension is the largest number of named internal holes which, together with all original marks, form an admissible tuple. In other words the holes can all avoid divisibility up to every prescribed finite cutoff.

**All four cap-163 placements support at least 17 rough holes.** The two longer ones have exactly 17 and each has just one maximal rough set. The shorter pair has exactly **21**, again unique at maximum size. For the forward A,c,A,C,C placement, by prime 73 there are 22 holes outside the singleton-residue covers. To obtain the unique 21-set, leave out just block 3 offset 288. There is also an inclusion-maximal 20-set, leaving out block 3 offset 58 and block 5 offset 228 instead. These are incomparable choices. Reflection preserves both sizes and the two covering alternatives. The longer pair has no corresponding secondary maximal cube.

| Maximum number of rough holes | Placements | Maximum-size sets, summed across placements |
|---:|---:|---:|
|15|20|24|
|16|6|10|
|17|14|32|
|18|12|12|
|19|6|10|
|20|20|30|
|21|4|4|

The other two dimension-21 placements are the single-switch variants of the short reflected pair; their complete small-guard fence needs cap 167 rather than 163. Thus changing the marked switch can change the complete-fence cap without changing the roughness dimension. In [Euler's all-order expansion](https://github.com/eliottcassidy2000/math/blob/857906d0062211fbc3700d771aad66e221113fb6/research/euler-gilbreath-fence-all-order-mertens-polynomial.md), the last nonzero coefficient has precisely this degree: a subset contributes positively if and only if the enlarged tuple is admissible. At the dimension-21 placements the last coefficient of the alternating polynomial is the negative singular-series ratio of a **single** named subset.

## Why the certificate is finite

For a fixed prime, list every mask of holes hit by any of its mark-safe residues. For each group retain inclusion-minimal masks. After joining primes, again keep inclusion-minimal unions. This is exact for finding the inclusion-maximal complementary rough sets: any discarded mask contains a retained mask, and inclusion is preserved under future unions. Forced-covered holes are prestripped, and larger primes than the number of marks plus all residual holes cannot prevent any rough set from surviving. The replay checks that cardinality is at most 300 in every case. These are exact admissibility statements, not assertions that any marked tuple consists of actual primes.

Conditionally, if Dickson–Hardy–Littlewood holds, any displayed maximal rough set of size d yields all 2^d prime/composite patterns in a single start class for each finite cutoff after its witnessing masks are available. First choose a safe phase for the entire enlarged tuple. Any extra site slated to be composite is forced by its own new prime above the cutoff and footprint, leaving every other marked site and extra site untouched. CRT gives a progression; Dickson–Hardy–Littlewood then supplies infinitely many starts for the remaining prime forms. This applies to the displayed cap-163 cubes and does not produce unconditional prime windows.

## Replay

The input records are the full 82 placements from the cited census (tape ordering A,B,C,a,b,c). The antichain can alternatively be checked by testing admissibility of each returned rough set and nonadmissibility after adjoining any omitted hole.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[
{"types":[0,0,0,0,2],"starts":[0,909549630990,1203362940780,1782958217040,5261140146388],"cap":179},
{"types":[0,0,0,1,2],"starts":[0,909549630990,1203362940780,1782958217040,5261140146388],"cap":179},
{"types":[0,1,0,0,2],"starts":[0,909549630990,1203362940780,1782958217040,5261140146388],"cap":179},
{"types":[0,1,0,1,2],"starts":[0,909549630990,1203362940780,1782958217040,5261140146388],"cap":179},
{"types":[0,1,5,5,0],"starts":[0,1032473802360,3013300827906,4651248679446,5373637959690],"cap":167},
{"types":[0,5,4,0,4],"starts":[0,3890501992746,4560837060276,5285739368910,5522144237106],"cap":193},
{"types":[0,5,4,1,4],"starts":[0,3890501992746,4560837060276,5285739368910,5522144237106],"cap":193},
{"types":[0,5,0,2,2],"starts":[0,2346030053736,2626695451380,4018959046228,5793662827078],"cap":163},
{"types":[0,5,1,2,2],"starts":[0,2346030053736,2626695451380,4018959046228,5793662827078],"cap":167},
{"types":[0,2,5,2,0],"starts":[0,2172419361238,2186964837426,2587372099438,6278279547540],"cap":179},
{"types":[0,2,5,2,1],"starts":[0,2172419361238,2186964837426,2587372099438,6278279547540],"cap":179},
{"types":[0,3,2,2,1],"starts":[0,116157811266,2787932589568,5233476630508,7281081998190],"cap":167},
{"types":[0,3,2,2,1],"starts":[0,116157811266,2787932589568,5536659840838,7281081998190],"cap":163},
{"types":[0,1,2,5,2],"starts":[0,1995342629280,3212924506918,3805280516406,7508800811638],"cap":173},
{"types":[0,2,2,0,4],"starts":[0,121526607328,5233476630508,7440147214500,7676552082696],"cap":181},
{"types":[0,2,2,1,4],"starts":[0,121526607328,5233476630508,7440147214500,7676552082696],"cap":181},
{"types":[1,5,2,3,2],"starts":[0,248064704256,3912766840108,4668144730746,4960857143368],"cap":193},
{"types":[1,1,5,5,0],"starts":[0,1032473802360,3013300827906,4651248679446,5373637959690],"cap":167},
{"types":[1,3,1,2,3],"starts":[0,236404868196,961307176830,1631642244358,5522144237106],"cap":193},
{"types":[1,4,1,2,3],"starts":[0,236404868196,961307176830,1631642244358,5522144237106],"cap":193},
{"types":[1,3,1,2,4],"starts":[0,236404868196,961307176830,1631642244358,5522144237106],"cap":193},
{"types":[1,4,1,2,4],"starts":[0,236404868196,961307176830,1631642244358,5522144237106],"cap":193},
{"types":[1,5,4,0,4],"starts":[0,3890501992746,4560837060276,5285739368910,5522144237106],"cap":193},
{"types":[1,5,4,1,4],"starts":[0,3890501992746,4560837060276,5285739368910,5522144237106],"cap":193},
{"types":[1,4,5,3,2],"starts":[0,236404868196,3301759908816,5522144237106,7005280204048],"cap":181},
{"types":[1,4,5,4,2],"starts":[0,236404868196,3301759908816,5522144237106,7005280204048],"cap":181},
{"types":[1,3,5,5,3],"starts":[0,236404868196,2443075452186,7555025475366,7676552082696],"cap":181},
{"types":[1,4,5,5,3],"starts":[0,236404868196,2443075452186,7555025475366,7676552082696],"cap":181},
{"types":[1,0,4,5,5],"starts":[0,3008407351950,3959155589886,5648250715476,7701151305216],"cap":173},
{"types":[1,1,4,5,5],"starts":[0,3008407351950,3959155589886,5648250715476,7701151305216],"cap":173},
{"types":[2,2,5,0,0],"starts":[0,239378649510,2724454568078,2817498862052,6838970936672],"cap":179},
{"types":[2,2,5,1,0],"starts":[0,239378649510,2724454568078,2817498862052,6838970936672],"cap":191},
{"types":[2,2,0,2,5],"starts":[0,1134204151080,3470268599672,6348776894460,7243200649928],"cap":239},
{"types":[2,2,1,2,5],"starts":[0,1134204151080,3470268599672,6348776894460,7243200649928],"cap":239},
{"types":[2,5,3,5,5],"starts":[0,894423755468,3772932050258,6108996498848,7243200649928],"cap":239},
{"types":[2,5,4,5,5],"starts":[0,894423755468,3772932050258,6108996498848,7243200649928],"cap":239},
{"types":[2,0,0,0,0],"starts":[0,5535662390132,6445212021122,6739025330912,7318620607172],"cap":173},
{"types":[2,0,1,0,0],"starts":[0,5535662390132,6445212021122,6739025330912,7318620607172],"cap":173},
{"types":[2,0,0,0,1],"starts":[0,5535662390132,6445212021122,6739025330912,7318620607172],"cap":179},
{"types":[2,0,1,0,1],"starts":[0,5535662390132,6445212021122,6739025330912,7318620607172],"cap":179},
{"types":[2,2,1,3,4],"starts":[0,2052900589740,3741995715332,4692743953268,7701151305218],"cap":173},
{"types":[2,2,1,4,4],"starts":[0,2052900589740,3741995715332,4692743953268,7701151305218],"cap":173},
{"types":[2,2,0,4,1],"starts":[0,3654261210600,4597556871782,6710172776678,7836196065572],"cap":211},
{"types":[2,2,1,4,1],"starts":[0,3654261210600,4597556871782,6710172776678,7836196065572],"cap":211},
{"types":[3,0,5,5,2],"starts":[0,274700896974,1706719462320,4784285603970,5093224789282],"cap":179},
{"types":[3,2,2,4,3],"starts":[0,722389280242,2360337131782,4341164157330,5373637959690],"cap":167},
{"types":[3,2,2,4,4],"starts":[0,722389280242,2360337131782,4341164157330,5373637959690],"cap":167},
{"types":[3,5,2,5,3],"starts":[0,3690907448100,4091314710112,4105860186300,6278279547540],"cap":179},
{"types":[3,3,2,5,5],"starts":[0,4021472074620,4114516368592,6599592287160,6838970936670],"cap":179},
{"types":[3,4,2,5,5],"starts":[0,4021472074620,4114516368592,6599592287160,6838970936670],"cap":191},
{"types":[3,2,2,3,1],"starts":[0,1295514863272,4958253602932,5055507527070,7164924186924],"cap":179},
{"types":[3,3,3,3,5],"starts":[0,579595276260,873408586050,1782958217040,7318620607170],"cap":173},
{"types":[3,3,4,3,5],"starts":[0,579595276260,873408586050,1782958217040,7318620607170],"cap":173},
{"types":[3,4,0,0,2],"starts":[0,159065216310,3884789719314,5195460330564,7976030855422],"cap":173},
{"types":[3,4,0,1,2],"starts":[0,159065216310,3884789719314,5195460330564,7976030855422],"cap":167},
{"types":[4,0,5,5,2],"starts":[0,274700896974,1706719462320,4784285603970,5093224789282],"cap":173},
{"types":[4,5,2,5,3],"starts":[0,3690907448100,4091314710112,4105860186300,6278279547540],"cap":179},
{"types":[4,0,5,5,0],"starts":[0,2109416659854,2206670583990,5869409323650,7164924186924],"cap":179},
{"types":[4,5,5,0,3],"starts":[0,1744422157350,4493149408620,7164924186924,7281081998190],"cap":163},
{"types":[4,5,5,0,3],"starts":[0,2047605367680,4493149408620,7164924186924,7281081998190],"cap":167},
{"types":[4,3,3,3,5],"starts":[0,579595276260,873408586050,1782958217040,7318620607170],"cap":179},
{"types":[4,3,4,3,5],"starts":[0,579595276260,873408586050,1782958217040,7318620607170],"cap":179},
{"types":[4,1,3,5,5],"starts":[0,1126023288894,3238639193790,4181934854970,7836196065570],"cap":211},
{"types":[4,1,4,5,5],"starts":[0,1126023288894,3238639193790,4181934854970,7836196065570],"cap":211},
{"types":[4,4,0,0,2],"starts":[0,159065216310,3884789719314,5195460330564,7976030855422],"cap":167},
{"types":[4,4,0,1,2],"starts":[0,159065216310,3884789719314,5195460330564,7976030855422],"cap":167},
{"types":[5,0,5,2,4],"starts":[0,292712412624,1048090303260,4712792439112,4960857143370],"cap":193},
{"types":[5,2,2,3,0],"starts":[0,308939185312,3386505326962,4818523892310,5093224789284],"cap":179},
{"types":[5,2,2,3,1],"starts":[0,308939185312,3386505326962,4818523892310,5093224789284],"cap":173},
{"types":[5,3,3,3,3],"starts":[0,3478181929350,4057777205610,4351590515400,5261140146390],"cap":179},
{"types":[5,3,3,4,3],"starts":[0,3478181929350,4057777205610,4351590515400,5261140146390],"cap":179},
{"types":[5,4,3,3,3],"starts":[0,3478181929350,4057777205610,4351590515400,5261140146390],"cap":179},
{"types":[5,4,3,4,3],"starts":[0,3478181929350,4057777205610,4351590515400,5261140146390],"cap":179},
{"types":[5,5,3,2,3],"starts":[0,1774703780850,3166967375700,3447632773342,5793662827080],"cap":163},
{"types":[5,5,4,2,3],"starts":[0,1774703780850,3166967375700,3447632773342,5793662827080],"cap":167},
{"types":[5,0,2,1,4],"starts":[0,1483135966944,3703520295232,6768875335854,7005280204050],"cap":181},
{"types":[5,1,2,1,4],"starts":[0,1483135966944,3703520295232,6768875335854,7005280204050],"cap":181},
{"types":[5,2,5,4,3],"starts":[0,3703520295232,4295876304720,5513458182360,7508800811640],"cap":173},
{"types":[5,3,3,1,0],"starts":[0,2780570524860,4091241136110,7816965639114,7976030855424],"cap":173},
{"types":[5,4,3,1,0],"starts":[0,2780570524860,4091241136110,7816965639114,7976030855424],"cap":167},
{"types":[5,3,3,1,1],"starts":[0,2780570524860,4091241136110,7816965639114,7976030855424],"cap":167},
{"types":[5,4,3,1,1],"starts":[0,2780570524860,4091241136110,7816965639114,7976030855424],"cap":167}
];
function rough(X, configs) {
const P=Array.from({length:300},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const pc=(x)=>{let j=0;while(x){x&=x-1n;j++;}return j};
function minimal(S){const a=[...S].sort((x,y)=>pc(x)-pc(y));const z=[];
 for(const x of a)if(!z.some(y=>(x&y)===y))z.push(x);return z;}
return configs.map(({types,starts,cap})=>{
const A=types.flatMap((j,i)=>X[j].map(x=>starts[i]+x));
const H=types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(y=>!X[j].includes(y)).map(x=>starts[i]+x));
const R=P.map(p=>{const M=new Set(A.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(r=>!M.has(r));});
if(R.some(a=>!a.length))throw Error("bad marks");
const U=H.filter(x=>P.every((p,i)=>R[i].length!==1||x%p!==R[i][0]));
if(A.length+U.length>300)throw Error("prime cap");
const last=Math.max(...P.filter((p,i)=>R[i].length===1));
let V=[0n], trace=[];
for(let i=0;i<P.length;i++){
  const p=P[i], O=minimal(new Set(R[i].map(r=>U.reduce((m,x,j)=>m|(x%p===r?1n<<BigInt(j):0n),0n))));
  if(O[0]!==0n){const Y=new Set;for(const v of V)for(const z of O)Y.add(v|z);V=minimal(Y);}
  if(p>=last)trace.push([p,U.length-pc(V[0]),V.length]);
}
const d=U.length-pc(V[0]), best=V.filter(v=>U.length-pc(v)===d);
return {types,starts,cap,last,u:U.length,d,n:best.length,m:V.length,first:trace.find(x=>x[1]===d)[0],U,best:best.map(String),antichain:V.map(String)};
});}
const z=rough(X,rows), hist={};
for(const x of z){hist[x.d]??=[0,0];hist[x.d][0]++;hist[x.d][1]+=x.n;}
if(JSON.stringify(hist)!=='{"15":[20,24],"16":[6,10],"17":[14,32],"18":[12,12],"19":[6,10],"20":[20,30],"21":[4,4]}')throw Error("histogram");
const a=z.filter(x=>x.cap===163).sort((x,y)=>x.starts.at(-1)-y.starts.at(-1));
if(String(a.map(x=>x.d))!=="21,21,17,17"||String(a.map(x=>x.m))!=="2,2,1,1"||
   String(a[0].antichain)!=="8192,1049088")throw Error("lowest-cap placements");
```
