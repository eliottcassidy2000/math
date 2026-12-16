# Two exact product floors for a free XOR reserve in the 24-read Collatz bank

Keep the original fourteen reads, the twenty tables, and the same side 17917453517. Require both distance five and a full-four-pattern XOR triangle made of three **fresh** reads. The [optimal total is 24 reads](https://github.com/eliottcassidy2000/math/blob/885c4bd523f685b817c1b01593175cee19510308/research/collatz-two-error-bank-fresh-xor-optimal-twenty-four.md). Among such banks the minimum largest **new** product is **285062290626636442777**. There is a second sharp floor for triangles in which one product separates no retained twin:

| Retained-twin scores of the triangle | Integer quotient floor | Physical product floor |
|---|---:|---:|
| 1, 1, 2 | 285062290626636442755 | 285062290626636442777 |
| 0, 2, 2 | 298363182235938673308 | 298363182235938673317 |

The scores distinguish nine named twins: discard just the one indexed by 144. These are physical product bounds, not bounds on the largest coordinate.

## Why the triangle and seven remaining products can be searched separately

The retained twins collectively need eighteen extra distinctions; each quotient word gives at most two. The remaining seven reads can give at most fourteen. An XOR triangle contributes an even number of distinctions to each named twin, because the three bits of the difference word sum to zero mod 2. Its total is therefore even, at least four, and not six: the two-score words contain [no XOR triple](https://github.com/eliottcassidy2000/math/blob/6df07ae06d15c76c10bb48df6f673f59eb38c2a4/research/collatz-optimal-two-error-bank-no-free-xor.md). The only possible score profiles are 112 and 022.

It follows that exactly two retained twins get both needed distinctions from the triangle. Each of the other seven gets exactly two from the seven additional reads. Viewing each two-score read as an edge, those seven reads form a 2-regular multigraph on the seven remaining named twins. Parallel edges must be paid for with distinct products. The degree condition alone is not sufficient: the replay charges all unsatisfied named pairs in addition to those degrees.

A threshold sweep lists quotient-word intervals and the first two unused integer products per word. Two suffice in the completion because a third repetition of a two-score edge overfills both endpoint degrees. A triangle word cannot also occur in the completion: a one- or zero-score word is ineligible and a two-score triangle word touches the two already completed twins. This makes the integer search exact even when an interval contains enormous stock. At each integer floor, the remaining gap to the physical floor consists of only 22 or 9 consecutive products. The replay certifies their complete factorizations and rules out all in-square decompositions, then rechecks the relaxed search with just those products removed. Finally, actual factors attain each physical floor and all 190 distances are verified.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n],v=6144n*1373n+1n,U=2124n*v-895n,N=v*U;
const mod=(x,p)=>(x%p+p)%p;
const m=a.map(x=>(x*N-mod(x*1229n-4n*1227n,6144n))/4n);m.push(...m.map(x=>x+12n));
const base=[[3612,0,"11211062577","12174161419"],[4032,0,"12230250084","12457281452"],[5704,0,"13792614953","15626833882"],[6016,-376,"14608841176","15560736583"],[6136,0,"14837216927","15626833882"],[6192,-387,"15036227487","15560736583"],[7176,0,"16337144513","16597564698"],[7224,0,"16018491489","17040966134"],[7316,0,"16299624757","16960325437"],[7316,-165,"15765420286","17535018754"],[7488,0,"16597564698","17047455144"],[7544,0,"16337144513","17448721862"],[7708,0,"16255618951","17917453517"],[7708,25,"16431430563","17725741884"]];
const R=U*U;
function products(rows){
 return rows.map(([y,c,us,ws])=>{
  const x=BigInt(us),z=BigInt(ws),P=x*z;
  if(x<1n||z<x||z>U||P!==BigInt(y)*N/4n+BigInt(c)) throw Error('product');
  return P;
 });
}
const PB=products(base);
const dist=(B,i,j)=>B.reduce((s,P)=>s+Number((P/m[i]^P/m[j])&1n),0);

const word=p=>m.reduce((w,b,i)=>w|Number(p/b&1n)<<i,0), pop=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
const D=1023^32, delta=w=>(w^(w>>10))&D;
const words=new Map();
for(let p=1n;p<=R;){const q=m.reduce((s,h)=>{const z=(p/h+1n)*h;return z<s?z:s;},R+1n),w=word(p);if(!words.has(w))words.set(w,[]);words.get(w).push([p,q]);p=q;}
const tr=[];
const full=1048575;
for(const x of words.keys())for(const y of words.keys())if(x<y){const z=x^y;if(z<=y||!words.has(z)||!(x&y)||!(x&~y)||!(~x&y)||!((~x&~y)&full))continue;
 const W=[x,y,z],claims=W.map(w=>pop(delta(w))).sort();if(claims.reduce((a,b)=>a+b,0)===4)tr.push([W,claims.join(''),delta(x)|delta(y)|delta(z)]);}

const req=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++){const z=5-dist(PB,i,j);if(z>0)req.push([i,j,z]);}
const effect=new Map([...words.keys()].map(w=>[w,req.map(([i,j])=>(w>>i^w>>j)&1)]));
function stock(cap,ban=new Set()){
 const m=new Map();for(const [w,S] of words){const q=[];for(const [a,b] of S){for(let x=a;x<b&&x<=cap&&q.length<2;x++)if(!PB.includes(x)&&!ban.has(x))q.push(x);if(q.length===2)break;}if(q.length)m.set(w,q);}
 return m;
}
const G=[...words.keys()].filter(w=>pop(delta(w))===2);
function find(cap,ban,profile="", supplied=null) {
 const q=supplied??stock(cap,ban),ls=tr.filter(([T,c])=>(!profile||c===profile)&&T.every(w=>q.has(w)));
 let nodes=0;
 for(const [T,c,g] of ls){
  const E=G.filter(w=>!(delta(w)&g)&&q.has(w));
  const C=Array.from({length:10},(_,i)=>E.filter(w=>delta(w)>>i&1)),left=Array.from({length:10},(_,i)=>((D^g)>>i&1)*2);
  const available=new Map(E.map(w=>[w,q.get(w).length]));const S=[],need=req.map(([i,j,k],z)=>Math.max(0,k-T.reduce((s,w)=>s+effect.get(w)[z],0)));
  function rec(n){
   nodes++;
   if(!n)return need.every(x=>x<=0);
   if(need.some(x=>x>n))return false;
   let best=null;
   for(let i=0;i<10;i++)if(left[i]){
    const f=C[i].filter(w=>available.get(w)&&left.every((b,j)=>b||!(delta(w)>>j&1)));
    if(f.reduce((s,w)=>s+available.get(w),0)<left[i])return false;
    if(!best||f.length<best.length)best=f;
   }
   if(!best)return false;
   for(const w of best){
    const b=delta(w),h=effect.get(w);
    for(let i=0;i<10;i++)left[i]-=b>>i&1;
    for(let i=0;i<need.length;i++)need[i]-=h[i];
    available.set(w,available.get(w)-1);S.push(w);
    if(rec(n-1))return true;
    S.pop();available.set(w,available.get(w)+1);
    for(let i=0;i<need.length;i++)need[i]+=h[i];
    for(let i=0;i<10;i++)left[i]+=b>>i&1;
   }return false;
  }
  if(rec(7)){const bank=[...T,...S].map(w=>q.get(w).shift());return {bank,T,c,nodes};}
 }return {nodes};
}

const pcRows=`
3 2 2
5 2 2 2
7 3 2 3
11 2 2 5
13 2 2 2 3
17 3 2 2 2 2
19 2 2 3 3
23 5 2 11
29 2 2 2 7
31 3 2 3 5
37 2 2 2 3 3
41 6 2 2 2 5
43 3 2 3 7
47 5 2 23
53 2 2 2 13
59 2 2 29
61 2 2 2 3 5
67 2 2 3 11
71 7 2 5 7
73 5 2 2 2 3 3
79 3 2 3 13
83 2 2 41
89 3 2 2 2 11
97 5 2 2 2 2 2 3
101 2 2 2 5 5
103 5 2 3 17
107 2 2 53
109 6 2 2 3 3 3
113 3 2 2 2 2 7
131 2 2 5 13
137 3 2 2 2 17
149 2 2 2 37
151 6 2 3 5 5
157 5 2 2 3 13
163 2 2 3 3 3 3
167 5 2 83
173 2 2 2 43
179 2 2 89
197 2 2 2 7 7
199 3 2 3 3 11
223 3 2 3 37
227 2 2 113
233 3 2 2 2 29
251 6 2 5 5 5
271 6 2 3 3 3 5
277 5 2 2 3 23
281 3 2 2 2 5 7
317 2 2 2 79
331 3 2 3 5 11
347 2 2 173
349 2 2 2 3 29
367 6 2 3 61
397 5 2 2 3 3 11
433 5 2 2 2 2 3 3 3
443 2 2 13 17
461 2 2 2 5 23
487 3 2 3 3 3 3 3
503 5 2 251
563 2 2 281
593 3 2 2 2 2 37
641 3 2 2 2 2 2 2 2 5
643 11 2 3 107
661 2 2 2 3 5 11
733 6 2 2 3 61
757 2 2 2 3 3 3 7
887 5 2 443
953 3 2 2 2 7 17
967 5 2 3 7 23
977 3 2 2 2 2 61
991 6 2 3 3 5 11
997 7 2 2 3 83
1051 7 2 3 5 5 7
1193 3 2 2 2 149
1201 11 2 2 2 2 3 5 5
1283 2 2 641
1427 2 2 23 31
1429 6 2 2 3 7 17
1451 2 2 5 5 29
1657 11 2 2 2 3 3 23
1693 2 2 2 3 3 47
1949 2 2 2 487
2339 2 2 7 167
2621 2 2 2 5 131
2861 2 2 2 5 11 13
2927 5 2 7 11 19
2939 2 2 13 113
3121 7 2 2 2 2 3 5 13
3319 6 2 3 7 79
3407 5 2 13 131
3527 5 2 41 43
3823 3 2 3 7 7 13
3917 2 2 2 11 89
3989 2 2 2 997
4019 2 2 7 7 41
4591 11 2 3 3 3 5 17
4889 3 2 2 2 13 47
4957 2 2 2 3 7 59
5717 2 2 2 1429
5923 2 2 3 3 7 47
6553 10 2 2 2 3 3 7 13
7307 2 2 13 281
7669 2 2 2 3 3 3 71
7879 3 2 3 13 101
8017 5 2 2 2 2 3 167
8039 11 2 4019
8693 2 2 2 41 53
8707 5 2 3 1451
9311 7 2 5 7 7 19
9631 3 2 3 3 5 107
11383 5 2 3 7 271
11437 2 2 2 3 953
12011 2 2 5 1201
13499 6 2 17 397
14753 3 2 2 2 2 2 461
17749 2 2 2 3 3 17 29
18433 5 2 2 2 2 2 2 2 2 2 2 2 3 3
23371 2 2 3 5 19 41
23459 2 2 37 317
24023 5 2 12011
25579 2 2 3 3 7 7 29
25633 5 2 2 2 2 2 3 3 89
29429 2 2 2 7 1051
30223 3 2 3 3 23 73
30677 2 2 2 7669
31541 3 2 2 5 19 83
32059 2 2 3 3 13 137
46919 11 2 23459
55849 14 2 2 2 3 13 179
62581 2 2 2 3 5 7 149
64217 3 2 2 2 23 349
70249 23 2 2 2 3 2927
78721 7 2 2 2 2 2 2 2 3 5 41
117721 22 2 2 2 3 3 3 5 109
138727 3 2 3 3 3 7 367
143567 5 2 23 3121
144139 3 2 3 24023
157273 5 2 2 2 3 6553
174337 5 2 2 2 2 2 2 2 2 3 227
190711 3 2 3 3 5 13 163
199081 17 2 2 2 3 3 5 7 79
233551 3 2 3 3 3 5 5 173
243553 5 2 2 2 2 2 3 43 59
384817 5 2 2 2 2 3 8017
405269 2 2 2 71 1427
425977 5 2 2 2 3 17749
470179 2 2 3 3 3 8707
625811 2 2 5 62581
684239 17 2 97 3527
974213 2 2 2 243553
1281541 14 2 2 3 5 13 31 53
1656559 3 2 3 3 3 30677
1898867 2 2 17 55849
1989517 2 2 2 3 29 5717
1990039 15 2 3 29 11437
2213837 2 2 2 41 13499
2594503 5 2 3 3 144139
2936737 19 2 2 2 2 2 3 3 3 3 11 103
2977729 7 2 2 2 2 2 2 3 13 1193
4307291 2 2 5 13 17 1949
8445421 2 2 2 3 3 5 46919
8658961 17 2 2 2 2 3 5 109 331
10819489 11 2 2 2 2 2 3 43 2621
10945057 5 2 2 2 2 2 3 23 4957
13779793 5 2 2 2 2 3 3 13 17 433
14357201 6 2 2 2 2 5 5 11 13 251
25843747 5 2 3 4307291
28714403 2 2 14357201
32912531 10 2 5 7 470179
33374167 12 2 3 7 31 25633
41956667 2 2 83 197 1283
76630187 2 2 17 461 4889
97527707 2 2 1657 29429
111986689 7 2 2 2 2 2 2 2 2 2 2 2 3 11 1657
220915879 6 2 3 3823 9631
328624823 5 2 2339 70249
411773683 3 2 3 31 2213837
415630129 7 2 2 2 2 3 8658961
489834419 2 2 29 8445421
574040111 7 2 5 7 43 190711
585166243 5 2 3 97527707
694985323 2 2 3 61 1898867
1023753463 5 2 3 103 1656559
1062576059 2 2 17 397 78721
1456536451 12 2 3 5 5 37 67 3917
3335912857 10 2 2 2 3 3 3 17 53 61 281
3354953089 7 2 2 2 2 2 2 2 3 277 31541
13343651429 2 2 2 3335912857
21241898401 19 2 2 2 2 2 3 5 5 23 384817
22097393057 3 2 2 2 2 2 347 1990039
89309270893 2 2 2 3 223 33374167
114353458127 5 2 29 991 1989517
295400314709 2 2 2 199 593 625811
757741464971 2 2 5 7 7 7 220915879
886233607003 2 2 3 3 3 3 397 13779793
3309167303329 7 2 2 2 2 2 3 37 3989 233551
4345431408827 2 2 19 114353458127
12246262263409 7 2 2 2 2 3 199081 1281541
21534167605777 10 2 2 2 2 3 7 563 967 117721
272520358679489 3 2 2 2 2 2 2 8693 489834419
644830737488521 14 2 2 2 3 5 11 23 37 574040111
2005334364811163 2 2 7 11 151 7879 10945057
2859659430065371 3 2 3 3 5 2936737 10819489
5851512657579367 3 2 3 3 3 19 149 14753 2594503
7037011296912697 5 2 2 2 3 11 19 3407 411773683
9722451931331393 3 2 2 2 2 2 2 11 41 317 1062576059
10548876535789381 2 2 2 3 5 47 11383 328624823
45138151624196471 7 2 5 7 644830737488521
64988713185784943 5 2 103 887 1693 6553 32059
69408884983354381 6 2 2 3 3 3 5 17 29 179 1456536451
316384340318131457 3 2 2 2 2 2 2 2 2 7 233 757741464971
3904962885296389627 2 2 3 30223 21534167605777
49727197039323112219 7 2 3 3 7 13 37 67 12246262263409
74590795558984668329 3 2 2 2 2939 143567 22097393057
298363182235938673309 2 2 2 3 3 3 7 13 37 67 12246262263409
`;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const pow=(a,k,n)=>{let z=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const certified=new Set([2n]);
for(const line of pcRows.trim().split("\n")){
 const [p,w,...L]=line.split(" ").map(BigInt);
 if(L.some(d=>!certified.has(d))||L.reduce((a,b)=>a*b,1n)!==p-1n||
  pow(w,p-1n,p)!==1n||L.some(d=>gcd(pow(w,(p-1n)/d,p)-1n,p)!==1n))throw Error('Lucas');
 certified.add(p);
}
const exclusions=new Set();
for(const [s,L] of [["285062290626636442755",["3","3","5","11","41","157273","89309270893"]],["285062290626636442756",["2","2","3354953089","21241898401"]],["285062290626636442757",["17","53","316384340318131457"]],["285062290626636442758",["2","3","174337","272520358679489"]],["285062290626636442759",["7","23371","2977729","585166243"]],["285062290626636442760",["2","2","2","5","733","9722451931331393"]],["285062290626636442761",["3","28714403","3309167303329"]],["285062290626636442762",["2","157","9311","7307","13343651429"]],["285062290626636442763",["61","443","10548876535789381"]],["285062290626636442764",["2","2","3","3","3","13","71","2859659430065371"]],["285062290626636442765",["5","47","199","64217","138727","684239"]],["285062290626636442766",["2","7","11","425977","4345431408827"]],["285062290626636442767",["3","37","37","69408884983354381"]],["285062290626636442768",["2","2","2","2","173","8039","18433","694985323"]],["285062290626636442769",["23","41956667","295400314709"]],["285062290626636442770",["2","3","5","31","757","974213","415630129"]],["285062290626636442771",["73","3904962885296389627"]],["285062290626636442772",["2","2","19","641","5851512657579367"]],["285062290626636442773",["3","3","7","643","7037011296912697"]],["285062290626636442774",["2","17","977","76630187","111986689"]],["285062290626636442775",["5","5","503","25579","886233607003"]],["285062290626636442776",["2","2","2","3","5923","2005334364811163"]],["298363182235938673308",["2","2","3","3","3","7","13","37","67","12246262263409"]],["298363182235938673309",["298363182235938673309"]],["298363182235938673310",["2","5","661","45138151624196471"]],["298363182235938673311",["3","2861","3319","405269","25843747"]],["298363182235938673312",["2","2","2","2","2","2939","143567","22097393057"]],["298363182235938673313",["4591","64988713185784943"]],["298363182235938673314",["2","3","49727197039323112219"]],["298363182235938673315",["5","7","11","23","32912531","1023753463"]],["298363182235938673316",["2","2","74590795558984668329"]]]){
 const p=BigInt(s),f=L.map(BigInt),D=[1n];
 if(f.some(x=>!certified.has(x))||f.reduce((a,b)=>a*b,1n)!==p)throw Error('factorization');
 for(const d of f)D.push(...D.slice().map(x=>x*d).filter(x=>x<=U));
 if(D.some(x=>x*U>=p))throw Error('factorable');
 exclusions.add(p);
}
const expect=[["112","285062290626636442755","285062290626636442777"],["022","298363182235938673308","298363182235938673317"]];
for(const [kind,l,h] of expect){
 if(find(BigInt(l)-1n,undefined,kind).bank||!find(BigInt(l),undefined,kind).bank||
    find(BigInt(h)-1n,exclusions,kind).bank)throw Error('optimal floor');
}
for(const [kind,inventory] of [["022",[[432550,[["151108708936362557962","11131034951","13575441062"]]],[649838,[["149181591117969336664","9419463682","15837588652"]]],[1012680,[["298363182235938673317","17773497351","16786970867"]]],[76234,[["287593994427270674130","17394824655","16533308046"],["287593994427270674154","17548176729","16388824826"]]],[690859,[["192107195857081080984","15844304676","12124684534"]]],[792326,[["285062290626636442777","16516891523","17258834099"]]],[569894,[["215534902668920237211","15665436797","13758627063"]]],[120341,[["282946239688792906070","17875977587","15828294610"],["282946239688792906080","17694619380","15990524216"]]]]],["112",[[139416,[["103006336724312161024","9046706272","11386059592"]]],[328785,[["209564616094290258640","12705512990","16493990936"]]],[468169,[["44588216190274523108","4181374942","10663529774"]]],[436526,[["136485285490908116540","10424440310","13092816634"],["136485285490908116541","10448588079","13062557779"]]],[690859,[["192107195857081080984","15844304676","12124684534"]]],[792326,[["285062290626636442777","16516891523","17258834099"]]],[569894,[["215534902668920237211","15665436797","13758627063"]]],[120341,[["282946239688792906070","17875977587","15828294610"],["282946239688792906080","17694619380","15990524216"]]]]]]){
 const rows=inventory.flatMap(([w,V])=>V.map(([p,a,b])=>[w,BigInt(p),BigInt(a),BigInt(b)]));
 for(const [w,p,a,b] of rows)if(a<1n||b<1n||a>U||b>U||a*b!==p||word(p)!==w)throw Error('physical');
 const prod=rows.map(x=>x[1]), t=rows.slice(0,3).map(x=>x[0]);
 if(rows.length!==10||new Set([...PB,...prod]).size!==24||!tr.some(([T,c])=>c===kind&&T.every(w=>t.includes(w)))||
    prod.reduce((a,b)=>a>b?a:b,0n)!==BigInt(expect.find(x=>x[0]===kind)[2]))throw Error('bank');
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist([...PB,...prod],i,j)<5)throw Error('distance');
}
```
