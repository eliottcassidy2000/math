# Eight of the 82 mixed five-block packings have genuine three-hole conflicts

This answers the question raised by the [cap-163 and nearest-placement conflict graphs](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md). Take all 82 placements in the [dimension census](https://github.com/eliottcassidy2000/math/blob/5b545d156b90929ec3eb9ab381cdf29ca9ce899e/research/gilbreath-five-fence-roughness-dimension-census.md), retain every prime mark, and first discard holes that cannot individually be kept rough. Across the resulting 82 named hypergraphs, exactly **60 minimal forbidden pairs and 16 minimal forbidden triples** occur (counting each placement separately). There are **no minimal conflicts of size four or higher**. All triples are caused by the wheel at prime 79.

The triples occur in eight placements: four switch variants at the forward relative-start vector
`0, 909549630990, 1203362940780, 1782958217040, 5261140146388`
and their four reflections. Each of these placements has 19 individually eligible holes and the same two pair and two triple obstructions. Write b:o for block b, local offset o. At the forward vector the minimal conflicts are
```
{2:190,5:200}, {3:162,5:200}               (prime 53)
{2:58,2:142,5:42}, {2:58,2:142,5:200}      (prime 79).
```
In particular a pairwise graph loses exactly two genuine constraints per affected placement. These four hyperedges involve six free candidates; the other 13 variables are unconstrained. The exact unweighted compatible-subset polynomial is
```
(1+t)^13 · [ (1+t)^2((1+t)^3−t³) + t(1+t)((1+t)^2−t²) ].
```
To see this directly, split on retaining 5:200. Without it the two pair partners are freely selectable, and the remaining triple is merely forbidden as a whole. With it, both pair partners are excluded, at most one of 2:58 and 2:142 can remain, and 5:42 is free. Thus the maximal sets are three of size 17 and two of size 16 in each of the eight placements. This is an unweighted residue statement, not a ranking by singular-series mass or actual primes.

## Proof of exhaustion

For each prime p, find the classes missed by the already marked sites. After removing single-hole impossibilities, group the eligible holes by residue. A minimal set that fills this particular wheel chooses *exactly one* hole from each missed class. If any missed class contains no eligible hole, p cannot produce a conflict. Form these Cartesian products, then discard a conflict if it properly contains a conflict from any prime. This gives the global minimal conflicts exactly. Finite cutoff 300 is enough here because every placement has at most 300 marks plus individually eligible holes. The replay reads the 82 finite placements and the six tapes as copied from the linked census.

For perspective the higher-order phenomenon need not stop at three in abstract offset boards. Given a finite family of nonempty minimal forbidden subsets of named holes, assign each subset E a distinct odd prime p_E>|E|. Take a common mark count at least max(p_E−|E|). At p_E occupy exactly p_E−|E| classes with marks, and put the members of E one each in the missing classes; put all other holes into a marked class. At every other prime up to the total number of sites, put all sites in a single residue class. CRT gives distinct positive even representatives (multiples of the common modulus can separate any ties). The desired subsets are then precisely the minimal wheel obstructions. This general construction ignores the bounded-gap frontier geometry, which is why the observed arity-three maximum above is meaningful.

## Exact replay

```js
function replay(){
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

const P=Array.from({length:299},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
function pc(m){let n=0;while(m){m&=m-1n;n++;}return n;}
const out=rows.map(({types,starts,cap})=>{
 const A=types.flatMap((j,i)=>X[j].map(x=>starts[i]+x)),
 H=types.flatMap((j,i)=>Array.from({length:X[j].at(-1)-1},(_,k)=>k+1).filter(y=>!X[j].includes(y)).map(x=>[i+1,x,starts[i]+x]));
 const R=P.map(p=>{const M=new Set(A.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(r=>!M.has(r));});
 const U=H.filter(h=>P.every((p,i)=>R[i].length!==1||h[2]%p!==R[i][0]));
 if(A.length+U.length>300)throw Error("prime cap");
 const J=new Map();
 for(let i=0;i<P.length;i++){
  const p=P[i],O=R[i].map(r=>U.flatMap((h,j)=>h[2]%p===r?[1n<<BigInt(j)]:[]));
  if(O.some(L=>!L.length))continue;
  function cart(k,m){if(k===O.length){if(!J.has(m))J.set(m,new Set());J.get(m).add(p);}else for(const z of O[k])cart(k+1,m|z);}
  cart(0,0n);
 }
 const K=[];
 for(const m of [...J.keys()].sort((a,b)=>pc(a)-pc(b)))if(!K.some(s=>(m&s)===s))K.push(m);
 return {types,starts,cap,U:U.length,K:K.map(m=>({j:pc(m),p:[...J.get(m)],H:U.filter((_,i)=>m>>BigInt(i)&1n).map(a=>a.slice(0,2))}))};
});
return out;
}
const a=replay(), H={};let t=0;
for(const p of a){
 if(p.K.some(e=>e.j===3)){t++;if(p.K.filter(e=>e.j===3).length!==2||p.K.filter(e=>e.j===3).some(e=>String(e.p)!=="79"))throw Error("triple");}
 for(const e of p.K)H[e.j]=(H[e.j]??0)+1;
}
if(a.length!==82||t!==8||JSON.stringify(H)!=='{"2":60,"3":16}')throw Error("census");
console.log(a.filter(p=>p.K.some(e=>e.j===3)));
```
