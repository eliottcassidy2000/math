# A missing report is not a lost bucket in the four-class flag game

Start with the [exact two-false-report frontier](https://github.com/eliottcassidy2000/math/commit/2e6fcef1370cdbc0cfda7006b5b22f257f07118c) for four actual lost divisor buckets and the same four shift-15 CRT classes. Now allow both two wrong binary replies and e located *query-report* erasures. An erased read consumes its physical label without telling us whether that bucket was really lost. This does not increase the number of actual failed buckets.

| Extra reserve primes | No missing report (adaptive/fixed) | One missing report (adaptive/fixed) | Two missing reports |
|---:|---:|---:|---:|
| 561 | 9/11 | **12/14** | impossible |
| 562 | 6/6 | **8/8** | impossible |
| 563 | 0/0 | 0/0 | 0 |

Impossible means even the complete physical flag stock cannot choose a surviving class. The 563 construction protects a fixed class before any reads. This concerns selection among the four pinned completions, not arbitrary covers or prime endpoints.

## Why the prior count profiles still suffice

Any mixed-fault optimum below 563 is an optimum candidate already allowed by the two-false-only storage search: if it tolerates a missing read, it also works if no read goes missing. Thus the eleven count profiles through 562 from the prior exact storage proof exhaust the possibilities. Constant safe sites, extra incidences after a site is safe in all four classes, and flag columns constant on the dangerous worlds cannot help: replace each read of a constant column by its common truthful answer. The nonconstant coordinates retain physical multiplicities, not just types.

The adaptive state keeps the viable world sets at zero, one, and two wrong reports. A queried type has three successor branches: 0, 1, or (if allowed) missing. The latter leaves the world sets unchanged but decrements both the unused-coordinate count and the missing-report budget. A leaf is allowed exactly when the union of the classes killed by its surviving worlds is not all four classes. For fixed reads, puncture every set of e selected coordinates and test each projected Hamming neighborhood of radius two by the same union rule. Exactly e punctures suffice, since restoring truthful coordinates cannot invalidate an existing strategy. The checks consider simultaneous unions, not just pairwise distances of the worlds.

## Eight named flags still fit through prime 181

There is only one eight-read profile at 562, in the old site order: (2,0,2,1,3,4,4,4,4,2). An eight-read fixed bank uses five and eleven, the base flag seventeen, one reserve at each of sites 46 and 161, and all three reserves at site 64. Choose a matching of all ten double-hit labels with 113 on (46,159) and 127 on (34,161). These are genuine physical labels for the two needed flags. The three site-64 reserves must be singletons and can be labelled 173,179,181. The fixed answer is therefore **5,11,17,113,127,173,179,181**. No smaller largest queried prime works at depth eight: all three site-64 labels are essential even with every other coordinate offered, and every one of the ten reserve primes below 170 is required by the storage budget for a double hit. Assigning the remaining singletons in increasing prime order keeps the reserve cap 4327.

The [archive reserve-alphabet chart](https://github.com/eliottcassidy2000/abstract-structures/commit/c126c3364f2ffeffdbed829da902d54348a37a8e) motivates grouping by effect, while the [last-claimed-pair feedback rule](https://github.com/eliottcassidy2000/abstract-structures/commit/28953134fb10b8cbf63b163f4efd536dbed045f0) distinguishes a missing symbol from one that spends a lie. Three lateral draws: [Kaprekar's 6174 register](https://github.com/eliottcassidy2000/math/commit/45aa79d996c5eeeb8a6b0a246a8a1042256b0efb), [the odd moving Ferrers block](https://github.com/eliottcassidy2000/math/commit/adee8a125eb8b8e82361f7820be3dfde8813216d), and [the square-window CRT's physical false-square obstruction](https://github.com/eliottcassidy2000/math/commit/647fcb98333b04fff1086d0079d52e15d95f0188).

## Exact replay

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);
function build(V,a){
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)].sort((x,y)=>x-y)).filter(S=>S.length<=4));
 if(supp.flat().some(S=>S.length!==4))throw Error("small");
 const W=[...new Map(supp.flat().map(S=>[S.join(),S])).values()];if(W.length>=30)throw Error("size");
 const F=W.map(S=>supp.reduce((b,L,i)=>b|(L.some(T=>T.join()===S.join())?1<<i:0),0));
 const all=(1<<W.length)-1, D=new Uint8Array(1<<W.length);for(let k=1;k<D.length;k++){let j=31-Math.clz32(k&-k);D[k]=D[k&(k-1)]|F[j];}
 return {W,F,D,all};
}
function solve(C,e,t,omit=[]){
 const {W,F,D,all}=C,G=new Map();
 const lab=[...new Set(W.flat())].filter(q=>!omit.includes(q));
 for(const q of lab){let m=W.reduce((a,S,i)=>a|(S.includes(q)?1<<i:0),0);if(m&&m!==all){if(!G.has(m))G.set(m,[]);G.get(m).push(q);}}
 const M=[...G.keys()],A=M.map(m=>G.get(m).length),R=[];let z=1;for(let a of A){R.push(z);z*=a+1;}
 const memo=new Map();
 function rec(b,r,d,e){
  if(D[b.reduce((a,c)=>a|c,0)]!==15)return true;if(!d)return false;
  let k=b.join()+"/"+r+"/"+d+"/"+e; if(memo.has(k))return memo.get(k);
  for(let i=0;i<M.length;i++)if(Math.floor(r/R[i])%(A[i]+1)){
   let m=M[i],next=r-R[i];
   if(e&&!rec(b,next,d-1,e-1))continue;
   if(rec(b.map((x,j)=>(x&m)|((b[j-1]??0)&~m)),next,d-1,e)&&rec(b.map((x,j)=>(x&~m)|((b[j-1]??0)&m)),next,d-1,e)){memo.set(k,true);return true;}
  }
  memo.set(k,false);return false;
 }
 let ad=0, max=A.reduce((x,y)=>x+y,0);while(ad<=max&&!rec([all,...Array(t).fill(0)],z-1,ad,e))ad++;
 if(ad>max)return {ad:null,fi:null,worlds:W.length,groups:[...G]};
 function correct(L){
  const Q=W.map((_,i)=>L.reduce((m,v,j)=>m|(v>>i&1)<<j,0));
  function subs(keep,j,e){
   if(e){
    for(let i=j;i<L.length;i++)if(!subs(keep^(1<<i),i+1,e-1))return false;
    return true;
   }
   const B=new Map();
   for(let i=0;i<W.length;i++){
    function edits(x,j,t){
     let k=(B.get(x)??0)|F[i];if(k===15)return false;B.set(x,k);
     if(t)for(let z=j;z<L.length;z++)if(keep>>z&1&&!edits(x^(1<<z),z+1,t-1))return false;
     return true;
    }
    if(!edits(Q[i]&keep,0,t))return false;
   }
   return true;
  }
  return subs((1<<L.length)-1,0,e);
 }
 const a=[];let win=null;function brute(i,d){
  if(!d){if(correct(a.flatMap((v,j)=>Array(v).fill(M[j])))){win=a.slice();while(win.length<M.length)win.push(0);return true;}return false;}
  if(i===A.length||A.slice(i).reduce((x,y)=>x+y,0)<d)return false;
  for(let x=0;x<=Math.min(d,A[i]);x++){a.push(x);let ok=brute(i+1,d-x);a.pop();if(ok)return true;}
  return false;
 }
 let fi=ad;while(fi<=max&&!brute(0,fi))fi++;
 return {ad,fi:fi<=max?fi:null,worlds:W.length,base:win?.flatMap((v,j)=>G.get(M[j]).slice(0,v)),groups:[...G]};
}
const V=X.map((x,i)=>[x,starts.map(y=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n))]).filter(([,A])=>A.some(z=>z.join()!==A[0].join()));
const A=[[1,0,2,2,3,3,4,4,4,2],[1,0,2,2,3,3,4,4,4,3],[1,0,2,2,3,4,4,4,4,2],[1,0,2,2,4,3,4,4,4,2],[1,0,3,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,3],[2,0,2,1,3,4,4,4,4,2],[2,0,2,1,4,3,4,4,4,2],[2,0,2,2,3,3,4,4,4,2],[2,0,3,1,3,3,4,4,4,2]];


const got=[];
for(let e of [0,1,2])for(let j=0;j<A.length;j++){const r=solve(build(V,A[j]),e,2);got.push([e,j,r.ad,r.fi]);}
const at=(e,j)=>got.find(x=>x[0]===e&&x[1]===j).slice(2);
if(String(at(1,5))!=="12,14"||String(at(1,7))!=="8,8"||
 got.some(([e,j,ad,fi])=>e===1&&(j===0||j===5)&&(ad<12||fi<14))||
 got.some(([e,j,ad,fi])=>e===1&&j!==7&&ad<=8)||
 got.some(([e,j,ad,fi])=>e===2&&(ad!==null||fi!==null)))throw Error("frontier");
const C=build(V,A[7]),R=solve(C,1,2);
if(R.base.join()!=="5,11,10300,17,10900,10400,10401,10402"||solve(C,1,2,[10402]).ad!==null)throw Error("named lower or upper");
const pairs=[[167,1,168],[163,1,164],[157,1,158],[151,2,153],[149,2,151],[137,2,139],[139,3,142],[131,3,134],[127,34,161],[113,46,159]];
const need=X.map((x,i)=>{let j=V.findIndex(v=>v[0]===x);return j<0?Math.max(0,5-d[i]):A[7][j];});
if(new Set(pairs.map(g=>g[0])).size!==10||pairs.some(([p,x,y])=>!Q.includes(p)||y-x!==p||!legal(p,x)))throw Error("pairs");
for(const [p,x,y] of pairs){need[X.indexOf(x)]--;need[X.indexOf(y)]--;}
if(need.some(q=>q<0)||need[X.indexOf(64)]!==3||need.reduce((a,b)=>a+b,0)!==552)throw Error("stock");

```
