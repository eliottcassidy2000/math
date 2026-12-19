# Mixed fives: switch-blind exclusion through 10^40 and the 21-hole maximum

**Actual-prime exclusion, finite.** [Weil's common-mark test](https://github.com/eliottcassidy2000/math/blob/f5cb8b804866ea169b77aa5477b59af6a1666374/research/weil-gilbreath-all-82-quintuples-mark-only-10e36.md) extends through **10^40**. At each of the 38 vectors of relative starts in the [82-placement census](https://github.com/eliottcassidy2000/math/blob/3ad819623ed7c5e8c0e958186ae33c8cf20ed214/research/erdos-gilbreath-all-mixed-fives-no-prime-start-through-10e40.md), discard all marks that depend on which variants are chosen at that vector. These common cores comprise eight sets of size 233, twenty of size 234, and ten of size 235. None has a marked-prime first start through 10^40, using primes through 131. The CRT prefilter splits into 9,780 phase classes with 32,678,411 candidate class/start pairs, down from 70,250,013 in the per-variant run.

**Rough-hole freedom, exact and then conditional.** This answers the question from [the nearest placement's two 17-hole cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/73a48a2f5acf9d6b34e658ca8915286addd5aca4/concepts/local-update-global-read/gilbreath-nearest-five-two-roughness-cubes.md): among the [four placements with guard cap 163](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md), the shorter reflected pair has **21** freely selectable holes, and the longer reflected pair has **17**. For the shorter pair, 22 holes survive the residues forced through 79; the unique best 79-mask covers just one of those, local offset 288 in block 3 in the forward orientation (4 under reflection). The 235 marks plus the other 21 holes form an admissible 256-tuple. For the longer pair the 17 holes left by the forced residues can all stay rough, and its 252-tuple is admissible.

Here the maximum dimension means the greatest number of internal holes whose union with the full set of marks is admissible; equivalently the holes and marks can stay free of every prime up to any specified finite cutoff. Across the 82 placements the dimension histogram is 15:20, 16:6, 17:14, 18:12, 19:6, 20:20, 21:4. In eight cases stopping at 79 overestimates the true maximum by exactly one. This distinguishes an open residue after a finite read from one that can survive every later prime.

**Why the maximum certificate works.** After removing holes hit by forced phases through 79, enumerate every union of covered holes under a legal choice of the other small-prime residues. Any admissible set of extra holes has to avoid one of these unions. For every such residual set, if marks plus candidate holes fill a larger prime wheel, a repair must empty an entire residue that contains no original mark. Branch over those residues and charge the number of holes removed. By cardinality, no prime beyond the number of sites needs testing. The program tries decreasing budgets beginning at the 79 bound, so the first admissible subset is optimal.

**Conditional only.** As in the linked roughness-cube argument, choose one CRT class avoiding the marks and selected holes for any prescribed finite prime cutoff. For each requested composite site among the selected holes, impose a separate fresh prime divisor above both the cutoff and the footprint; do the same for any other internal hole not already guarded, without touching the marks. On the resulting progression, the designated prime forms are admissible: primes dividing the progression avoid them by construction; other primes see a subset of the certifying admissible offsets. The Dickson–Hardy–Littlewood conjecture for linear forms would give infinitely many occurrences of each of the 2^21 patterns in the same original residue class, including the all-composite-hole five blocks. This is not an occurrence in the tested range or an unconditional claim of any occurrence. The bounded proof and the conditional unbounded cube are compatible.

## Replay

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const rows=[[[0,0,0,0,2],[0,909549630990,1203362940780,1782958217040,5261140146388]],[[0,0,0,1,2],[0,909549630990,1203362940780,1782958217040,5261140146388]],[[0,1,0,0,2],[0,909549630990,1203362940780,1782958217040,5261140146388]],[[0,1,0,1,2],[0,909549630990,1203362940780,1782958217040,5261140146388]],[[0,1,5,5,0],[0,1032473802360,3013300827906,4651248679446,5373637959690]],[[0,5,4,0,4],[0,3890501992746,4560837060276,5285739368910,5522144237106]],[[0,5,4,1,4],[0,3890501992746,4560837060276,5285739368910,5522144237106]],[[0,5,0,2,2],[0,2346030053736,2626695451380,4018959046228,5793662827078]],[[0,5,1,2,2],[0,2346030053736,2626695451380,4018959046228,5793662827078]],[[0,2,5,2,0],[0,2172419361238,2186964837426,2587372099438,6278279547540]],[[0,2,5,2,1],[0,2172419361238,2186964837426,2587372099438,6278279547540]],[[0,3,2,2,1],[0,116157811266,2787932589568,5233476630508,7281081998190]],[[0,3,2,2,1],[0,116157811266,2787932589568,5536659840838,7281081998190]],[[0,1,2,5,2],[0,1995342629280,3212924506918,3805280516406,7508800811638]],[[0,2,2,0,4],[0,121526607328,5233476630508,7440147214500,7676552082696]],[[0,2,2,1,4],[0,121526607328,5233476630508,7440147214500,7676552082696]],[[1,5,2,3,2],[0,248064704256,3912766840108,4668144730746,4960857143368]],[[1,1,5,5,0],[0,1032473802360,3013300827906,4651248679446,5373637959690]],[[1,3,1,2,3],[0,236404868196,961307176830,1631642244358,5522144237106]],[[1,4,1,2,3],[0,236404868196,961307176830,1631642244358,5522144237106]],[[1,3,1,2,4],[0,236404868196,961307176830,1631642244358,5522144237106]],[[1,4,1,2,4],[0,236404868196,961307176830,1631642244358,5522144237106]],[[1,5,4,0,4],[0,3890501992746,4560837060276,5285739368910,5522144237106]],[[1,5,4,1,4],[0,3890501992746,4560837060276,5285739368910,5522144237106]],[[1,4,5,3,2],[0,236404868196,3301759908816,5522144237106,7005280204048]],[[1,4,5,4,2],[0,236404868196,3301759908816,5522144237106,7005280204048]],[[1,3,5,5,3],[0,236404868196,2443075452186,7555025475366,7676552082696]],[[1,4,5,5,3],[0,236404868196,2443075452186,7555025475366,7676552082696]],[[1,0,4,5,5],[0,3008407351950,3959155589886,5648250715476,7701151305216]],[[1,1,4,5,5],[0,3008407351950,3959155589886,5648250715476,7701151305216]],[[2,2,5,0,0],[0,239378649510,2724454568078,2817498862052,6838970936672]],[[2,2,5,1,0],[0,239378649510,2724454568078,2817498862052,6838970936672]],[[2,2,0,2,5],[0,1134204151080,3470268599672,6348776894460,7243200649928]],[[2,2,1,2,5],[0,1134204151080,3470268599672,6348776894460,7243200649928]],[[2,5,3,5,5],[0,894423755468,3772932050258,6108996498848,7243200649928]],[[2,5,4,5,5],[0,894423755468,3772932050258,6108996498848,7243200649928]],[[2,0,0,0,0],[0,5535662390132,6445212021122,6739025330912,7318620607172]],[[2,0,1,0,0],[0,5535662390132,6445212021122,6739025330912,7318620607172]],[[2,0,0,0,1],[0,5535662390132,6445212021122,6739025330912,7318620607172]],[[2,0,1,0,1],[0,5535662390132,6445212021122,6739025330912,7318620607172]],[[2,2,1,3,4],[0,2052900589740,3741995715332,4692743953268,7701151305218]],[[2,2,1,4,4],[0,2052900589740,3741995715332,4692743953268,7701151305218]],[[2,2,0,4,1],[0,3654261210600,4597556871782,6710172776678,7836196065572]],[[2,2,1,4,1],[0,3654261210600,4597556871782,6710172776678,7836196065572]],[[3,0,5,5,2],[0,274700896974,1706719462320,4784285603970,5093224789282]],[[3,2,2,4,3],[0,722389280242,2360337131782,4341164157330,5373637959690]],[[3,2,2,4,4],[0,722389280242,2360337131782,4341164157330,5373637959690]],[[3,5,2,5,3],[0,3690907448100,4091314710112,4105860186300,6278279547540]],[[3,3,2,5,5],[0,4021472074620,4114516368592,6599592287160,6838970936670]],[[3,4,2,5,5],[0,4021472074620,4114516368592,6599592287160,6838970936670]],[[3,2,2,3,1],[0,1295514863272,4958253602932,5055507527070,7164924186924]],[[3,3,3,3,5],[0,579595276260,873408586050,1782958217040,7318620607170]],[[3,3,4,3,5],[0,579595276260,873408586050,1782958217040,7318620607170]],[[3,4,0,0,2],[0,159065216310,3884789719314,5195460330564,7976030855422]],[[3,4,0,1,2],[0,159065216310,3884789719314,5195460330564,7976030855422]],[[4,0,5,5,2],[0,274700896974,1706719462320,4784285603970,5093224789282]],[[4,5,2,5,3],[0,3690907448100,4091314710112,4105860186300,6278279547540]],[[4,0,5,5,0],[0,2109416659854,2206670583990,5869409323650,7164924186924]],[[4,5,5,0,3],[0,1744422157350,4493149408620,7164924186924,7281081998190]],[[4,5,5,0,3],[0,2047605367680,4493149408620,7164924186924,7281081998190]],[[4,3,3,3,5],[0,579595276260,873408586050,1782958217040,7318620607170]],[[4,3,4,3,5],[0,579595276260,873408586050,1782958217040,7318620607170]],[[4,1,3,5,5],[0,1126023288894,3238639193790,4181934854970,7836196065570]],[[4,1,4,5,5],[0,1126023288894,3238639193790,4181934854970,7836196065570]],[[4,4,0,0,2],[0,159065216310,3884789719314,5195460330564,7976030855422]],[[4,4,0,1,2],[0,159065216310,3884789719314,5195460330564,7976030855422]],[[5,0,5,2,4],[0,292712412624,1048090303260,4712792439112,4960857143370]],[[5,2,2,3,0],[0,308939185312,3386505326962,4818523892310,5093224789284]],[[5,2,2,3,1],[0,308939185312,3386505326962,4818523892310,5093224789284]],[[5,3,3,3,3],[0,3478181929350,4057777205610,4351590515400,5261140146390]],[[5,3,3,4,3],[0,3478181929350,4057777205610,4351590515400,5261140146390]],[[5,4,3,3,3],[0,3478181929350,4057777205610,4351590515400,5261140146390]],[[5,4,3,4,3],[0,3478181929350,4057777205610,4351590515400,5261140146390]],[[5,5,3,2,3],[0,1774703780850,3166967375700,3447632773342,5793662827080]],[[5,5,4,2,3],[0,1774703780850,3166967375700,3447632773342,5793662827080]],[[5,0,2,1,4],[0,1483135966944,3703520295232,6768875335854,7005280204050]],[[5,1,2,1,4],[0,1483135966944,3703520295232,6768875335854,7005280204050]],[[5,2,5,4,3],[0,3703520295232,4295876304720,5513458182360,7508800811640]],[[5,3,3,1,0],[0,2780570524860,4091241136110,7816965639114,7976030855424]],[[5,4,3,1,0],[0,2780570524860,4091241136110,7816965639114,7976030855424]],[[5,3,3,1,1],[0,2780570524860,4091241136110,7816965639114,7976030855424]],[[5,4,3,1,1],[0,2780570524860,4091241136110,7816965639114,7976030855424]]];
const G=new Map();
for(const [w,h] of rows){
 const a=new Set(w.flatMap((j,i)=>X[j].map(x=>x+h[i]))), k=h.join();
 if(G.has(k)){const old=G.get(k);old.A=old.A.filter(x=>a.has(x));}
 else G.set(k,{w,h,A:[...a]});
}
const input=[...G.values()];
const primes=Array.from({length:130},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
const B=10n**40n, tally=[];
for(const {w,h,A} of input) {
 const pairs=primes.map(p=>{const no=new Set(A.map(x=>(p-x%p)%p));const yes=Array.from({length:p},(_,a)=>a).filter(a=>!no.has(a));return {p,P:BigInt(p),yes,no:[...no]}});
 const prime0=x=>x>=2&&primes.every(p=>p*p>x||x%p!==0);
 for(let s=2;s<=2000;s++)if(A.filter(z=>z<=294).every(z=>prime0(s+z)))throw Error("small");
 let start=0n,M=1n;
 for(const {P,yes} of pairs.filter(x=>x.yes.length===1)){while(start%P!==BigInt(yes[0]))start+=M;M*=P;}
 
 const available=pairs.filter(x=>x.yes.length>1).sort((a,b)=>a.yes.length*b.p-b.yes.length*a.p||a.p-b.p);
 const basis=[]; let step=M;
 for(let i=0;B/step>100000n;i++){const e=available[i];basis.push(e);step*=e.P;}
 const chosen=new Set(basis.map(x=>x.p));
 const rest=pairs.filter(x=>x.yes.length!==1&&!chosen.has(x.p));
 let total=0n, phases=0, max=0, ws=[], checkpoint=0, nonzero=[];
 function sieve(s){
  const k0=s<=2000n?1n+(2000n-s)/step:0n; s+=k0*step; if(s>B)return; const N=1+Number((B-s)/step), used=new Uint8Array(N);let left=N;
  total+=BigInt(N);phases++;
  for(const {p,P,no} of rest){
   const a=Number(s%P),m=Number(step%P);let inv=1;while((m*inv)%p!==1)inv++;
   for(const t of no){const u=(t+p-a)*inv%p;
    for(let j=u;j<N;j+=p)if(!used[j]){
     used[j]=1;if(!--left){
      if(p>=max){if(p>max){max=p;ws=[];}const k=s+BigInt(j)*step;const b=A.filter(z=>(k+BigInt(z))%P===0n);ws.push([k.toString(),b]);}
      return;
     }
    }
   }
   if(p===127)checkpoint+=left;
  }
  for(let j=0;j<N;j++)if(!used[j])nonzero.push(String(s+BigInt(j)*step));
 }
 function dfs(i,s,m){
  if(s>B)return;
  if(i===basis.length){sieve(s);return;}
  const {p,P,yes}=basis[i],a=Number(s%P),b=Number(m%P);let inv=1;while((b*inv)%p!==1)inv++;
  for(const z of yes)dfs(i+1,s+m*BigInt((z+p-a)*inv%p),m*P);
 }
 dfs(0,start,M);
 tally.push({w,h,basis:basis.map(x=>x.p),M:String(M),start:String(start),step:String(step),phases,total:String(total),checkpoint,max,ws,nonzero});
}

function rough(X,rows){
const P=Array.from({length:350},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const pop=z=>z.toString(2).replace(/0/g,"").length,out=[];
for(const [w,h] of rows){
 const A=w.flatMap((j,k)=>X[j].map(x=>x+h[k]));
 const H=w.flatMap((j,k)=>Array.from({length:X[j].at(-1)-1},(_,x)=>x+1).filter(x=>!X[j].includes(x)).map(x=>[k+1,x+h[k]]));
 const R=P.map(p=>{const b=new Set(A.map(x=>x%p));return Array.from({length:p},(_,i)=>i).filter(r=>!b.has(r));});
 const U=H.filter(([,x])=>P.every((p,i)=>p>79||R[i].length!==1||x%p!==R[i][0]));
 let V=new Set([0n]);for(let i=0;P[i]<=79;i++){
  const masks=R[i].map(r=>U.reduce((a,[,x],j)=>a|((x%P[i]===r?1n:0n)<<BigInt(j)),0n));
  V=new Set([...V].flatMap(m=>masks.map(v=>m|v)));
 }
 const best=Math.min(...[...V].map(pop)), maxima=[...V].filter(m=>pop(m)===best);
 const good=maxima.filter(m=>{const W=A.concat(U.filter((q,i)=>!(m>>BigInt(i)&1n)).map(a=>a[1]));return !P.some(p=>p<=W.length&&new Set(W.map(x=>x%p)).size===p);});
 out.push({w,h,U,best,local:U.length-best,count:V.size,V:[...V].map(String),maxima:maxima.map(String),good:good.map(String)});
}
return out;}
function repair(X,data){
const P=Array.from({length:350},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const pop=z=>z.toString(2).replace(/0/g,"").length;
return data.map(o=>{
 if(o.good.length)return {...o,global:o.local};
 const A=o.w.flatMap((j,i)=>X[j].map(x=>o.h[i]+x));
 function test(mask,k,used=0n){
  const Y=o.U.filter((_,i)=>!(mask>>BigInt(i)&1n)).map(([,x])=>x);
  for(const p of P){if(p>A.length+Y.length)break;const a=new Set(A.map(x=>x%p)),z=new Map();
   Y.forEach(x=>{let j=o.U.findIndex(([,y])=>y===x);z.set(x%p,(z.get(x%p)??0n)|1n<<BigInt(j));});
   if(new Set([...a,...z.keys()]).size<p)continue;
   for(const [r,v] of z)if(!a.has(r)&&pop(v)<=k){const y=test(mask|v,k-pop(v),used|v);if(y!==null)return y;}
   return null;
  }
  return mask;
 }
 let ms=o.V.map(BigInt),global,win;
 for(let k=o.local;k>=0;k--){for(const m of ms){const n=o.U.length-pop(m);if(n<k)continue;const y=test(m,n-k);if(y!==null){global=k;win=String(y);break;}}if(global!==undefined)break;}
 return {...o,global,win};
});
}

const W=repair(X,rough(X,rows));
const hist={};for(const q of W)hist[q.global]=(hist[q.global]??0)+1;
if(JSON.stringify(hist)!=='{"15":20,"16":6,"17":14,"18":12,"19":6,"20":20,"21":4}'||
 W.filter(z=>z.global<z.local).length!==8||W.some(z=>z.local-z.global>1))
 throw Error("cube census");
const pick=[[0,5,0,2,2],[0,3,2,2,1],[4,5,5,0,3],[5,5,3,2,3]].map(w=>W.find(z=>z.w.join()===w.join()&&(
 z.h.at(-1)===5793662827078||z.h.at(-1)===5793662827080||z.h.at(-1)===7281081998190)));
if(pick.map(x=>x.global).join()!=="21,17,17,21"||pick.map(x=>x.good[0]).join()!=="8192,0,0,256")throw Error("cap-163 cubes");
if(input.length!==38||tally.some(x=>x.nonzero.length)||
 tally.reduce((s,x)=>s+x.phases,0)!==9780||
 tally.reduce((s,x)=>s+BigInt(x.total),0n)!==32678411n)throw Error("switch-blind");

```
