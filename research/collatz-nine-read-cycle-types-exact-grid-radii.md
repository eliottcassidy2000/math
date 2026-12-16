# Exact grid-displacement radii for all nine-read twin cycle types

Use the original fourteen T=1373 minus products, the original side U=17917453517, and the centers kN for 1≤k≤1927, with N=vU. Require nine fresh distinct physical products and distance five on the twenty named tables. The [unrestricted best radius](https://github.com/eliottcassidy2000/math/blob/3e1f5ea1bb6053266639ecb16718e3562feb29d1/research/collatz-two-error-exact-grid-displacement-radius.md) is `37786623890062949`. The [known labeled triangle-plus-hexagon](https://github.com/eliottcassidy2000/math/blob/291a14b86e8ac7c7b568e6b1b676d95609d94c49/research/heraclitus_collatz_nine_displaced_reads_sharp_physical_two_error_20261216.md) needs almost twice as much. **Relabeling cannot improve that shape.** Here is the complete classification over all labelings:

| Component sizes in the first-nine twin graph | Least physical grid radius |
|---|---:|
| 9, or 2+7, or 2+2+5 | 37786623890062949 |
| 2+3+4, or 2+2+2+3 | 37786623890063000 |
| 3+6 | 75573247780125934 |
| 4+5, or 3+3+3 | Impossible even with arbitrary integer products in the square |

A two-cycle uses two parallel edges and therefore two distinct products. The first three shapes can use the first physical 7611 product at the optimum; the middle two need the next one as well at these radii. The 3+6 optimum uses a product in the 5546 half-grid strip. All these statements fix the original fourteen products and do not price a change in the physical side, a product ceiling, or Collatz descent.

## Exhaustion and physical checks

The first nine named twins start at distance three, so together demand eighteen more distinctions. Every possible product in the entire square distinguishes at most two of them; exactly two must therefore be distinguished by each new product. Their graph is 2-regular with no loops. The complete list of possible component partitions of nine into parts at least two gives the eight cases in the table.

The full threshold sweep indexes each reading word by its exact half-open integer intervals. For a word, it is enough to retain its two closest eligible products to the grid, since three copies overfill each of its endpoints. This applies even if a chosen word has multiple admissible intervals. The algorithm enumerates every labeled 2-regular graph supported by these words, chooses words for its nine edges, and tests all remaining pair deficits. The traversal processes the least unfinished label and uses an unordered pair of its incident edges if its degree is still zero. This neither misses graphs nor depends on a preferred labeling.

For lower bounds we allow every integer product except 71 certified exclusions in three short windows. Factorizations are complete: primality calls here are deterministic by the [Sorenson–Webster twelve-base bound](https://arxiv.org/abs/1509.00864), since all input integers are strictly below 318665857834031151167461. The replay enumerates every possible factor at most U for each exclusion. Actual factor pairs meet every finite lower bound, with all 190 distances checked separately.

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
const D=511, delta=w=>(w^(w>>10))&D;
const words=new Map();
for(let p=1n;p<=R;){const q=m.reduce((s,h)=>{const z=(p/h+1n)*h;return z<s?z:s;},R+1n),w=word(p);if(!words.has(w))words.set(w,[]);words.get(w).push([p,q]);p=q;}

const req=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++){const z=5-dist(PB,i,j);if(z>0)req.push([i,j,z]);}
const support=[...words.keys()].filter(w=>pop(delta(w))===2);
const eff=new Map(support.map(w=>[w,req.flatMap(([i,j],k)=>(w>>i^w>>j)&1?[k]:[])]));
const abs=x=>x<0n?-x:x;
function dr(x){let k=(x+N/2n)/N;if(k<1n)k=1n;if(k>1927n)k=1927n;return abs(x-k*N);}
function near(S,ban=new Set()){
 const a=[];for(const [l,h] of S){
  const add=x=>{if(x>=l&&x<h&&!PB.includes(x)&&!ban.has(x))a.push(x);};
  for(let k=(l+N/2n)/N;k<=(h-1n+N/2n)/N;k++){
   const k0=k<1n?1n:k>1927n?1927n:k,m=k0*N,q=m<l?l:m>=h?h-1n:m;
   for(const dir of [-1n,1n]){let got=0;for(let x=q;x>=l&&x<h&&got<2;x+=dir)if(!PB.includes(x)&&!ban.has(x)){add(x);got++;}}
  }
 }
 return [...new Set(a)].sort((a,b)=>dr(a)<dr(b)?-1:dr(a)>dr(b)?1:a<b?-1:1).slice(0,2);
}
function family(Ban,cap=U*U){
 const A=new Map(support.map(w=>[w,near(words.get(w).map(([l,h])=>[l,h<cap+1n?h:cap+1n]).filter(([l,h])=>l<h),Ban)]).filter(([w,p])=>p.length));
 const edges=new Map();for(const [w,q] of A){const b=delta(w);if(!edges.has(b))edges.set(b,[]);edges.get(b).push(w);}
 const by=Array.from({length:9},(_,i)=>[...edges.keys()].filter(b=>b>>i&1));
 const N0=Array(9).fill(2), labels=[], patterns=new Map();
 function shape(labels){const G=Array.from({length:9},()=>[]);for(const b of labels){const [i,j]=[...G.keys()].filter(i=>b>>i&1);G[i].push(j);G[j].push(i);}
 const seen=new Set(),parts=[];for(let i=0;i<9;i++)if(!seen.has(i)){const S=[i];seen.add(i);for(let k=0;k<S.length;k++)for(const j of G[S[k]])if(!seen.has(j)){seen.add(j);S.push(j);}parts.push(S.length);}
 return parts.sort((a,b)=>a-b).join('+');}
 function assess(){
   const t=shape(labels), prior=patterns.get(t)??{count:0,score:null};patterns.set(t,prior);
   const L=labels.slice().sort((a,b)=>edges.get(a).length-edges.get(b).length||a-b), reqs=req.map(o=>o[2]),used=new Map(),stack=[];
   let best=prior.score, found=false;
   function apply(k,R){
    if(best!==null&&R>=best)return;
    if(reqs.some(x=>x>9-k))return;
    if(k===9){best=R;prior.score=R;prior.bank=stack.slice();prior.graph=labels.slice();found=true;return;}
    const b=L[k];
    for(const w of edges.get(b)){
     const j=used.get(w)??0, p=A.get(w)[j];if(p===undefined)continue;
     const r=dr(p),s=eff.get(w);used.set(w,j+1);stack.push(p);
     for(const i of s)reqs[i]--;
     apply(k+1,R>r?R:r);
     for(const i of s)reqs[i]++;
     stack.pop();used.set(w,j);
    }
   }
   apply(0,0n);prior.count++;
 }
 function dfs(){
  const i=N0.findIndex(n=>n>0);
  if(i<0){assess();return;}
  const D=by[i].filter(b=>N0.every((n,j)=>n||!(b>>j&1)));
  const w=N0[i];
  for(let k=0;k<D.length;k++){
   const b=D[k];for(let j=0;j<9;j++)N0[j]-=b>>j&1;labels.push(b);
   if(w===1)dfs();
   else for(let h=k;h<D.length;h++){
    const c=D[h];if(N0.some((n,j)=>!n&&(c>>j&1)))continue;
    for(let j=0;j<9;j++)N0[j]-=c>>j&1;labels.push(c);dfs();labels.pop();
    for(let j=0;j<9;j++)N0[j]+=c>>j&1;
   }
   labels.pop();for(let j=0;j<9;j++)N0[j]+=b>>j&1;
  }
 }
 dfs();return [...patterns];
}
const pow=(a,k,n)=>{let z=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)z=z*a%n;return z;};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n];
function probable(n){if(n<2n)return false;let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
return bases.every(a=>{if(a>=n)return true;let x=pow(a,d,n);if(x===1n||x===n-1n)return true;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)return true;}return false;});}
const prime=n=>n<318665857834031151167461n&&probable(n);

const T=`
5 7 6781 57326299 21138011
2 2 2 2 2 2 2 23688727 94847987461
3 41 4441 526494608493419
2 53 54601 49690498174453
13 29 762848791584272347
2 2 3 5 17 17 88389991 187640953
73 5861 14741 176053 259009
2 7 7 11279 260185530294941
3 3 487 1213 54093806266637
2 2 2 187723559 191501000167
5 5 11 23 37 154279 7965457847
2 3 19 220373 11447656187833
997 66089 94513 46181063
2 2 71898498606817668707
2 2 1949 36889942845981359
5 53 67 5407693 2995346771
2 3 7 109 5021683 12509925709
13 5281 4189095806844139
2 2 2 2 97 6451 127189 225845531
3 3 17 19 31 43 74217211275799
2 5 11 59 197 82793 2716910113
419 686381848275109009
2 2 3 62791 381681549939841
7 7 5869265192393279077
2 143796997213635337387
3 5 5 3469 675457 1636502009
2 2 2 41 103 8512727753589589
16787 2408683 7112578537
2 3 3 3 3 1775271570538707869
23 12504086714229159773
2 2 5 7 13 257 7417 82898566841
3 11 11329 8543 90045888931
2 127609 25933 43452598403
10357 119293 9043 25740581
2 2 2 2 2 3 347 8633345173729307
5 211 272600942585090687
2 17 148437973 56984386973
3 3 7 4564984038528105949
2 2 19 37 499 204957564080701
2543 6162437 18351896879
2 3 5 29 330567809686518017
287593994427270674791
2 2 2 11 101 32357560129080859
3 13 7374204985314632687
2 7 227 37813 2393231912221
5 504828469 113937312211
2 2 3 3 29741 268609732941871
287593994427270674797
2 47 3059510579013517817
3 641 149554859296552613
2 2 2 2 5 5 31 337 24923 2761391027
7 1398251 854713 34377661
2 3 23 157 494843 26824623979
11 11 17 139812345370573979
2 2 12289 5850638669282909
3 3 3 5 1399 4289 355035911413
2 13 89 12269 10129949766491
19 61 80051 2857693 1084711
2 2 2 3 7 239 1609 4451604636181
283 379 1021 2626203798997
2 5 277 103824546724646453
3 79 4297 23629 11951454731
2 2 43 618298151 2704290971
18451 15586905556732463
3 3 13 37 59 67 12246262263409
2 7 7 2351 202933 4482151951
5 325667 3321611 38745871
2 2 3 23 74281271 10221851041
11 19051328735844568967
2 31 89 7757 4896011943013
3 18377087 3801193955899
`.trim().split("\n"), ban=new Set();
let row=0;
for(const [s,k] of [["287593994427270674815",14],["287593994427270674764",50],["209564616094290258633",7]])for(let i=0;i<k;i++){
 const x=BigInt(s)+BigInt(i), F=T[row++].split(" ").map(BigInt);
 if(F.some(p=>!prime(p))||F.reduce((a,b)=>a*b,1n)!==x)throw Error('factor proof');
 const D=[1n];for(const p of F)D.push(...D.slice().map(a=>a*p).filter(a=>a<=U));
 if(D.some(a=>a*U>=x))throw Error('factorable');ban.add(x);
}
if(row!==T.length||[...words.keys()].some(w=>pop(delta(w))>2))throw Error('count or quota');
const result=new Map(family(ban).map(([t,o])=>[t,String(o.score)]));
const targets=new Map([["2+2+5","37786623890062949"],["2+7","37786623890062949"],["9","37786623890062949"],
 ["2+2+2+3","37786623890063000"],["2+3+4","37786623890063000"],["3+6","75573247780125934"],
 ["4+5","null"],["3+3+3","null"]]);
if(result.size!==targets.size||[...targets].some(([t,R])=>result.get(t)!==R))throw Error('relaxed radii');
for(const [t,F] of [["2+2+5",[["16703129109","17066400479"],["17791929237","16022000022"],["12290833841","17917453517"],["16167807409","17098604244"],["16845785682","17072162727"],["16018491489","9313086143"],["14225364161","9594502042"],["16021280775","17660650460"],["17045039258","16599917161"]]],["2+2+2+3",[["16703129109","17066400479"],["12290833841","17917453517"],["14174519553","15536360383"],["16845785682","17072162727"],["17499951823","16433987781"],["16018491489","16248363058"],["10678994326","13672403061"],["16021280775","17660650460"],["17045039258","16599917161"]]],["2+7",[["16703129109","17066400479"],["17791929237","16022000022"],["12290833841","17917453517"],["10308441286","17917453517"],["16167807409","17098604244"],["16845785682","17072162727"],["14225364161","9594502042"],["16021280775","17660650460"],["15087616823","10098060503"]]],["2+3+4",[["16703129109","17066400479"],["10721791223","17917453517"],["13714168483","15716220997"],["10308441286","17917453517"],["16845785682","17072162727"],["17499951823","16433987781"],["16018491489","9313086143"],["16021280775","17660650460"],["15087616823","10098060503"]]],["9",[["16703129109","17066400479"],["17606408286","16542800338"],["12290833841","17917453517"],["16167807409","17098604244"],["16845785682","17072162727"],["14225364161","9594502042"],["9916209017","9114935374"],["16021280775","17660650460"],["15087616823","10098060503"]]],["3+6",[["16703129109","17066400479"],["10721791223","17917453517"],["13714168483","15716220997"],["10308441286","17917453517"],["12705512990","16493990936"],["16845785682","17072162727"],["14225364161","9594502042"],["16021280775","17660650460"],["15087616823","10098060503"]]]]){
 const A=F.map(([i,j])=>{const a=BigInt(i),b=BigInt(j);if(a<1n||b<1n||a>U||b>U)throw Error('square');return a*b;});
 if(new Set([...PB,...A]).size!==23||String(A.reduce((z,p)=>dr(p)>z?dr(p):z,0n))!==targets.get(t))throw Error('witness');
 const G=Array.from({length:9},()=>[]);for(const p of A){const V=[...G.keys()].filter(i=>delta(word(p))>>i&1);
  if(V.length!==2)throw Error('edge');const [i,j]=V;G[i].push(j);G[j].push(i);}
 const seen=new Set(),sz=[];for(let i=0;i<9;i++)if(!seen.has(i)){const Q=[i];seen.add(i);
  for(let k=0;k<Q.length;k++)for(const j of G[Q[k]])if(!seen.has(j)){seen.add(j);Q.push(j);}sz.push(Q.length);}
 if(G.some(L=>L.length!==2)||sz.sort((a,b)=>a-b).join('+')!==t)throw Error('cycle type');
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(dist([...PB,...A],i,j)<5)throw Error('distance');
}

```
