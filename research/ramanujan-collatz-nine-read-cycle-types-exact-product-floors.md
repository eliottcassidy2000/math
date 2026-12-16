# Exact product floors for every nine-read twin cycle type

Keep the original fourteen reads and original square at T=1373 on the minus rail. The [exact grid-radius classification](https://github.com/eliottcassidy2000/math/blob/510e4a38e5af21add3feb4fdb4f99327ed6db82a/research/collatz-nine-read-cycle-types-exact-grid-radii.md) sorts nine-read repairs into four radius groups. If instead the objective is the largest **fresh product**, every feasible cycle type except one attains the [unrestricted product floor](https://github.com/eliottcassidy2000/abstract-structures/blob/54af17121325ae73a418bf4a644f04576e32226e/abstract-concepts/collatz-nine-displaced-repair-exact-physical-product-floor.md). In particular the triangle-plus-hexagon, expensive in displacement, pays **no** premium in largest product.

| First-nine twin cycle type | Minimum largest fresh product |
|---|---:|
| 9; 2+7; 2+2+5; 2+3+4; 3+6 | 287593994427270674130 |
| 2+2+2+3 | 287593994427270674154 |
| 4+5; 3+3+3 | impossible even with unrestricted integers |

The lone premium is 24 integer product units. This is not an optimization of the side or of the largest of all 23 products. The 2-cycles use separate owners with distinct products.

## Certificate

Use the linked grid-radius replay through the line defining `prime`, discarding its older `T` block and everything after it. Replace its functions `dr` and `near` by:
```js
function dr(x){return x;}
function near(S,ban){
 const A=[];
 for(const [l,h] of S){
  for(let x=l;x<h&&A.length<2;x++)if(!PB.includes(x)&&!ban.has(x))A.push(x);
  if(A.length===2)break;
 }
 return A;
}
```
The intervals of a word are sorted by construction. Its two smallest distinct available products suffice, since using the word three times would already overfill both of its required twin degrees. The rank-one objective is monotone in each chosen product. The stock search still checks every non-twin deficit, so these are results for the full twenty-table board. For a lower bound it is safe to allow every integer product except the following 32 proved exclusions; the square-eligible earliest values with this single exclusion window already give the stated lower bounds, without using any of the old displacement exclusions.

Append:
```js
const bad=[
["287593994427270674121","3","3","11","59","49237115977961081"],
["287593994427270674122","2","7","37","241","15287","150699129937"],
["287593994427270674123","17","19","29","929791","33021283859"],
["287593994427270674124","2","2","3","43","5113","8467","12874333609"],
["287593994427270674125","5","5","5","613","1153","2657","1225147741"],
["287593994427270674126","2","337","13807","15797","1956347381"],
["287593994427270674127","3","89797","1067570907815297"],
["287593994427270674128","2","2","2","2","1409","29082551","438648187"],
["287593994427270674129","7","53","271","397","344371","20922787"],
["287593994427270674131","287593994427270674131"],
["287593994427270674132","2","2","11","165367","39525583375609"],
["287593994427270674133","3","181","2843","186295825569617"],
["287593994427270674134","2","743","571","929","136193","2678887"],
["287593994427270674135","5","23","171252533","14603096953"],
["287593994427270674136","2","2","2","3","7","7","61","883","4540272846847"],
["287593994427270674137","2161","26927","496229","9959899"],
["287593994427270674138","2","246894127","582423725347"],
["287593994427270674139","3","3","1447","22083544070281093"],
["287593994427270674140","2","2","5","17","47","152857","117738285149"],
["287593994427270674141","184631","1557669050307211"],
["287593994427270674142","2","3","19","383","6586825945382041"],
["287593994427270674143","7","11","13","287306687739531143"],
["287593994427270674144","2","2","2","2","2","7951","100943","11197778519"],
["287593994427270674145","3","5","281","6379","10696202877557"],
["287593994427270674146","2","389","369658090523484157"],
["287593994427270674147","5569","51641945488825763"],
["287593994427270674148","2","2","3","3","15241","524159967680873"],
["287593994427270674149","31","264893","35022539767703"],
["287593994427270674150","2","5","5","7","787","1044087836003887"],
["287593994427270674151","3","151","173","3669741791107079"],
["287593994427270674152","2","2","2","29","211","9209","637965068339"],
["287593994427270674153","149","14694689","131350927973"]
];
const ban=new Set();
for(const [s,...f] of bad){
 const x=BigInt(s),F=f.map(BigInt);
 if(F.reduce((a,b)=>a*b,1n)!==x||F.some(p=>!prime(p)))throw Error("complete factorization");
 const D=[1n];for(const p of F)D.push(...D.slice().map(y=>y*p).filter(y=>y<=U));
 if(D.some(y=>y*U>=x))throw Error("factorable");
 ban.add(x);
}
const data={
"2+2+5":["287593994427270674130",[["16516891523","17258834099"],["16104334379","17700966952"],["9419463682","15837588652"],["12798367947","17206916143"],["16066036359","17206916143"],["17394824655","16533308046"],["9517371620","14340648967"],["17875977587","15828294610"],["17694619380","15990524216"]]],
"2+2+2+3":["287593994427270674154",[["16516891523","17258834099"],["9010416964","16204301676"],["12798367947","17206916143"],["15490790674","14216217149"],["17394824655","16533308046"],["17548176729","16388824826"],["14778568933","17611601403"],["17875977587","15828294610"],["17694619380","15990524216"]]],
"2+7":["287593994427270674130",[["16516891523","17258834099"],["9010416964","16204301676"],["15844304676","12124684534"],["12798367947","17206916143"],["12705512990","16493990936"],["17394824655","16533308046"],["9517371620","14340648967"],["17875977587","15828294610"],["17694619380","15990524216"]]],
"2+3+4":["287593994427270674130",[["16516891523","17258834099"],["15844304676","12124684534"],["15665436797","13758627063"],["9419463682","15837588652"],["12705512990","16493990936"],["17394824655","16533308046"],["9517371620","14340648967"],["17875977587","15828294610"],["17694619380","15990524216"]]],
"9":["287593994427270674130",[["16516891523","17258834099"],["15844304676","12124684534"],["12798367947","17206916143"],["12705512990","16493990936"],["17394824655","16533308046"],["9517371620","14340648967"],["17712399209","15308869783"],["17875977587","15828294610"],["9791031852","15560736583"]]],
"3+6":["287593994427270674130",[["16516891523","17258834099"],["15844304676","12124684534"],["15665436797","13758627063"],["11572287599","15960631465"],["12705512990","16493990936"],["17394824655","16533308046"],["9517371620","14340648967"],["17875977587","15828294610"],["9791031852","15560736583"]]],
"4+5":["null",null],
"3+3+3":["null",null]
};
if([...words.keys()].some(w=>pop(delta(w))>2))throw Error("degree saturation");
const bounds=new Map(family(ban).map(([t,o])=>[t,String(o.score)]));
for(const [t,[cap,F]] of Object.entries(data)){
 if(bounds.get(t)!==cap)throw Error("floor");
 if(!F)continue;
 const P=F.map(([a,b])=>{a=BigInt(a);b=BigInt(b);if(a<1n||b<1n||a>U||b>U)throw Error("physical");return a*b;});
 if(new Set([...PB,...P]).size!==23||String(P.reduce((r,p)=>p>r?p:r,0n))!==cap)throw Error("stock");
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist([...PB,...P],i,j)<5)throw Error("distance");
 const graph=Array.from({length:9},()=>[]);
 for(const p of P){
  const V=[...graph.keys()].filter(i=>delta(word(p))>>i&1);
  if(V.length!==2)throw Error("twins");
  const [a,b]=V;graph[a].push(b);graph[b].push(a);
 }
 const seen=new Set(),parts=[];
 for(let i=0;i<9;i++)if(!seen.has(i)){
  const Q=[i];seen.add(i);for(let k=0;k<Q.length;k++)for(const j of graph[Q[k]])if(!seen.has(j)){seen.add(j);Q.push(j);}
  parts.push(Q.length);
 }
 if(graph.some(L=>L.length!==2)||parts.sort((a,b)=>a-b).join("+")!==t)throw Error("shape");
}
```

The shape penalty switches when the objective changes. The 3+6 partition needs almost twice the optimal displacement but has a product-floor witness. In the 2+2+2+3 partition product capacity, rather than the displacement ordering, forces a second eligible binding product. This is a finite physical-stock result, not a Collatz-descent bound.
