# A sharp product floor for nine displaced reads, and eight with the reserve pinned

On the fixed T=1373 minus board, the [full-square nine-read result](https://github.com/eliottcassidy2000/math/blob/2105faea1ba14316105cb9ce5071135eaccadd3e/research/heraclitus_collatz_nine_displaced_reads_sharp_physical_two_error_20261216.md) corrects two errors on all twenty rows with 23 reads. The new result is the **least possible largest fresh product among nine-read repairs**:
```
287593994427270674130
```
The bottleneck is phase **7611**, not congruent to zero mod 4. Thus a search confined to tiny windows around centered (multiple-of-four) phases misses the winner even if it extends past phase 7611. This optimizes the fresh maximum product, not the largest coordinate or the maximum including pinned base products.

If the three specific XOR-reserve products at phases 2944, 1472, 1516 must stay pinned, the exact displaced cost drops from nine centered fresh reads to **eight** (25 total). Four distinction masks each have two *different* physical product owners. This settles the pinned variant in the full square; it does not allow rereads. None of these results proves a Collatz orbit claim.

## Why these are exact

In any nine-read repair, the first nine twins each need two distinctions. Each fresh read can distinguish at most two of those twins, as the integer quotient sweep confirms, so every one of the nine reads must hit exactly two. Interpret it as an edge of a degree-two multigraph on those nine twins. Sweep the half-open intervals cut out by multiples of the twenty table orders. Just 49 intervals contribute allowable edges. Check all 27 deficient base-table pairs, including the tenth twin, not just the degree-two graph. Even with relaxed repeat capacity two per interval, no bank fits below 287593994427270674121. The nine consecutive integers from there to the displayed physical optimum (exclusive) have no in-square divisor split. The replay uses factorizations with recursive exact Lucas certificates. The explicit bank meets all 190 pair distances.

With the reserve pinned, the remaining eleven pair demands are capped at one or two. Allow any integer-window distinction mask to repeat freely. At a nonterminal state, choose an outstanding requirement; some future read must hit it, and reads commute, so the recurrence tries each such mask first. Each transition reduces the remaining demand. This relaxed recurrence already needs eight reads. The literal factors realize the bound with eight distinct products.

## Complete exact replay (JavaScript, BigInt)

```js
function checkBank(old,X,R,bit){
 const P=X.map(([a,b])=>{a=BigInt(a);b=BigInt(b);if(a<1n||b<1n||a>R||b>R)throw Error("outside square");return a*b;});
 if(new Set([...old,...P]).size!==old.length+P.length)throw Error("reuse");
 const W=[...old,...P].map(bit);
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(W.reduce((d,w)=>d+((w>>i^w>>j)&1),0)<5)throw Error([i,j]);
 return P.reduce((a,b)=>a>b?a:b);
}
{
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n], v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const M=a.map(c=>(c*N-(c*1229n-4n*1227n+6144n)%6144n)/4n);
M.push(...M.map(x=>x+12n));
const bit=P=>M.reduce((s,m,i)=>s|(Number(P/m&1n)<<i),0);
const raw=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const base=raw.map(([y,d])=>BigInt(y)*N/4n+BigInt(d)), BW=base.map(bit);
const A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const d=5-BW.reduce((n,w)=>n+((w>>i^w>>j)&1),0);if(d>0)A.push([i,j,d]);}
const C=new Set([1n,R*R+1n]);
for(const m of M)for(let P=m;P<=R*R;P+=m)C.add(P);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const L=[...C].sort((a,b)=>a<b?-1:a>b?1:0),S=[];
for(let t=0;t<L.length-1;t++){const p=L[t],q=L[t+1]-1n,w=bit(p),twin=(w^w>>10)&1023;
 const mask=A.reduce((n,[i,j],k)=>n|(((w>>i^w>>j)&1)<<k),0);
 if(pop(twin&511)===2)S.push([String(p),String(q),w,twin,mask]);}

function solve9(d,available=null,cap=1e9){
 const S=d.S.map((r,i)=>[i,r[3],r[4],available?available[i]:2]).filter(x=>x[3]);
 const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 const F=(1<<d.A.length)-1,D=d.A.reduce((s,a,k)=>s|((a[2]===2)<<k),0);
 const sel=[],T=Array(10).fill(0),count=Array(d.S.length).fill(0);let seen=0;
 function rec(once,twice){
   seen++;
   if(sel.length===9)return once===F&&(twice&D)===D?[...sel]:null;
   const ok=([i,t])=>{for(let j=0;j<9;j++)if((t>>j&1)&&T[j]===2)return false;return true;};
   const pool=S.filter(x=>count[x[0]]<x[3]&&ok(x));
   const behind1=F&~once,behind2=D&~twice;
   if(pool.filter(x=>x[1]&512).reduce((z,x)=>z+x[3]-count[x[0]],0)<2-T[9])return null;
   let cov=0,dub=0;for(const [i,t,m,b] of pool){dub|=cov&m;if(b-count[i]>=2)dub|=m;cov|=m;}
   if(behind1&~cov || (behind2&once)&~cov || (behind2&~once)&~dub)return null;
   let best=null,bestn=1e9;
   for(let j=0;j<9;j++)if(T[j]<2){
     const X=pool.filter(x=>x[1]>>j&1),n=X.reduce((s,x)=>s+x[3]-count[x[0]],0);
     if(n<2-T[j])return null;
     if(n<bestn){best=X;bestn=n;}
   }
   if(!best)return null;
   const push=([i,t,m])=>{count[i]++;sel.push(i);for(let k=0;k<10;k++)T[k]+=t>>k&1;};
   const pop=([i,t,m])=>{count[i]--;sel.pop();for(let k=0;k<10;k++)T[k]-=t>>k&1;};
   for(const x of best){
     const [i,t,m]=x;
     push(x);let z=rec(once|m,twice|(once&m));pop(x);if(z)return z;
     if(seen>cap)break;
   }return null;
 }
 const sol=rec(0,0);return[sol,seen];
}
const P0=287593994427270674121n,d={A,S},j=S.findIndex(x=>BigInt(x[0])===P0);
if(j!==43||solve9(d,S.map((_,i)=>i<j?2:0))[0]!==null)throw Error("floor");
if(L.slice(0,-1).some(p=>pop((bit(p)^bit(p)>>10)&511)>2))throw Error("twin charge");
if(Array.from({length:10},(_,i)=>BW.reduce((s,w)=>s+((w>>i^w>>(i+10))&1),0)).some(x=>x!==3))throw Error("base twins");
if(checkBank(base,[["14340648967","9517371620"],["16533308046","17394824655"],["15283964149","13711404584"],["9234038203","16155617709"],["13928895929","13791990179"],["17258834099","16516891523"],["13758627063","15665436797"],["15828294610","17875977587"],["15990524216","17694619380"]],R,bit)!==287593994427270674130n)throw Error("bank");
function pow(x,e,n){let b=1n;x%=n;while(e){if(e&1n)b=b*x%n;x=x*x%n;e>>=1n;}return b;}
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a;}

const veto=[["3","3","11","59","49237115977961081"],["2","7","37","241","15287","150699129937"],["19","17","29","929791","33021283859"],["2","2","3","43","5113","8467","12874333609"],["5","5","5","613","1153","2657","1225147741"],["2","337","13807","15797","1956347381"],["3","89797","1067570907815297"],["2","2","2","2","1409","29082551","438648187"],["7","53","271","397","344371","20922787"]];
const cert={"2":[0,[]],"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"19":["2",["2","3","3"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"43":["3",["2","3","7"]],"47":["5",["2","23"]],"53":["2",["2","2","13"]],"59":["2",["2","29"]],"61":["2",["2","2","3","5"]],"67":["2",["2","3","11"]],"71":["7",["2","5","7"]],"83":["2",["2","41"]],"89":["3",["2","2","2","11"]],"101":["2",["2","2","5","5"]],"179":["2",["2","89"]],"191":["19",["2","5","19"]],"197":["2",["2","2","7","7"]],"199":["3",["2","3","3","11"]],"241":["7",["2","2","2","2","3","5"]],"269":["2",["2","2","67"]],"271":["6",["2","3","3","3","5"]],"283":["3",["2","3","47"]],"311":["17",["2","5","31"]],"337":["10",["2","2","2","2","3","7"]],"359":["7",["2","179"]],"397":["5",["2","2","3","3","11"]],"577":["5",["2","2","2","2","2","2","3","3"]],"613":["2",["2","2","3","3","17"]],"883":["2",["2","3","3","7","7"]],"1033":["5",["2","2","2","3","43"]],"1069":["6",["2","2","3","89"]],"1153":["5",["2","2","2","2","2","2","2","3","3"]],"1409":["3",["2","2","2","2","2","2","2","11"]],"1433":["3",["2","2","2","179"]],"1867":["2",["2","3","311"]],"2657":["3",["2","2","2","2","2","83"]],"3761":["3",["2","2","2","2","5","47"]],"3821":["3",["2","2","5","191"]],"5113":["19",["2","2","2","3","3","71"]],"6917":["2",["2","2","7","13","19"]],"7643":["2",["2","3821"]],"7867":["3",["2","3","3","19","23"]],"8467":["2",["2","3","17","83"]],"9293":["2",["2","2","23","101"]],"10331":["2",["2","5","1033"]],"11941":["10",["2","2","3","5","199"]],"13807":["5",["2","3","3","13","59"]],"15287":["5",["2","7643"]],"15797":["2",["2","2","11","359"]],"16141":["6",["2","2","3","5","269"]],"18671":["7",["2","5","1867"]],"20773":["2",["2","2","3","3","577"]],"43051":["2",["2","3","5","5","7","41"]],"83093":["2",["2","2","20773"]],"89681":["3",["2","2","2","2","5","19","59"]],"89797":["5",["2","2","3","7","1069"]],"110321":["6",["2","2","2","2","5","7","197"]],"128971":["2",["2","3","3","5","1433"]],"344371":["2",["2","3","5","13","883"]],"717449":["3",["2","2","2","89681"]],"929791":["3",["2","3","3","5","10331"]],"936179":["2",["2","29","16141"]],"1074691":["15",["2","3","3","5","11941"]],"1150867":["2",["2","3","3","17","3761"]],"1289711":["11",["2","5","128971"]],"15444941":["2",["2","2","5","7","110321"]],"20922787":["3",["2","3","3","3","3","3","43051"]],"29082551":["7",["2","5","5","7","83093"]],"101276297":["3",["2","2","2","11","1150867"]],"438648187":["2",["2","3","7867","9293"]],"1225147741":["2",["2","2","3","5","19","1074691"]],"1956347381":["3",["2","2","5","13","13","31","18671"]],"1552241991739":["3",["2","3","29","6917","1289711"]],"49237115977961081":["3",["2","2","2","5","13","61","1552241991739"]],"150699129937":["10",["2","2","2","2","3","31","101276297"]],"33021283859":["2",["2","1069","15444941"]],"12874333609":["17",["2","2","2","3","3","191","936179"]],"7715446547":["2",["2","19","283","717449"]],"1067570907815297":["3",["2","2","2","2","2","2","2","23","47","7715446547"]]};
const tested=new Set([2n]);
function prime(n){
 if(tested.has(n))return;
 const [s,L]=cert[n],b=BigInt(s),F=L.map(BigInt);
 if(F.some(q=>q<2n||q>=n)||F.reduce((s,q)=>s*q,1n)!==n-1n)throw Error("factor");
 for(const q of new Set(F)){prime(q);if(gcd(pow(b,(n-1n)/q,n)-1n,n)!==1n)throw Error("gcd");}
 if(pow(b,n-1n,n)!==1n)throw Error("full power");
 tested.add(n);
}
for(let i=0;i<veto.length;i++){
 const P=P0+BigInt(i),F=veto[i].map(BigInt);
 if(F.reduce((s,q)=>s*q,1n)!==P)throw Error("not product");
 for(const q of F)prime(q);
 let D=[1n];for(const q of F)D.push(...D.map(d=>d*q));
 if(D.some(d=>d<=R&&P/d<=R))throw Error("legal split");
}
}
{
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n], v=6144n*1373n+1n,R=2124n*v-895n,N=v*R;
const M=a.map(c=>(c*N-(c*1229n-4n*1227n+6144n)%6144n)/4n);
M.push(...M.map(x=>x+12n));
const bit=P=>M.reduce((s,m,i)=>s|(Number(P/m&1n)<<i),0);
const raw=[[3612,0],[4032,0],[5704,0],[6016,-376],[6136,0],[6192,-387],[7176,0],[7224,0],[7316,0],[7316,-165],[7488,0],[7544,0],[7708,0],[7708,25]];
const base=raw.map(([y,d])=>BigInt(y)*N/4n+BigInt(d)), BW=base.map(bit);
BW.push(...[2944,1472,1516].map(y=>bit(BigInt(y)*N/4n)));const A=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++){const d=5-BW.reduce((n,w)=>n+((w>>i^w>>j)&1),0);if(d>0)A.push([i,j,d]);}
const C=new Set([1n,R*R+1n]);
for(const m of M)for(let P=m;P<=R*R;P+=m)C.add(P);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const L=[...C].sort((a,b)=>a<b?-1:a>b?1:0),S=[];
for(let t=0;t<L.length-1;t++){const p=L[t],q=L[t+1]-1n,w=bit(p),twin=(w^w>>10)&1023;
 const mask=A.reduce((n,[i,j],k)=>n|(((w>>i^w>>j)&1)<<k),0);
 if(mask)S.push([String(p),String(q),w,twin,mask]);}

function pinSolve(d,opts=null){
 const F=(1<<d.A.length)-1,D=d.A.reduce((s,a,k)=>s|((a[2]===2)<<k),0),S=opts??[...new Set(d.S.map(x=>x[4]))];
 const L=d.A.map((_,j)=>S.filter(m=>m>>j&1));
 const cache=new Map();
 function go(u,v){
   if(u===F&&v===D)return [];
   const key=u|(v<<d.A.length);
   if(cache.has(key))return cache.get(key);
   let b=null;
   for(let j=0;j<d.A.length;j++)if(!(u>>j&1)||(D>>j&1)&&!(v>>j&1))if(!b||L[j].length<b.length)b=L[j];
   let ans=null;
   for(const m of b){const z=go(u|m,v|(u&m&D));if(z!==null&&(!ans||z.length+1<ans.length))ans=[m,...z];}
   cache.set(key,ans);return ans;
 }
 return [go(0,0),cache.size];
}
const prev=[...base,...[2944,1472,1516].map(y=>BigInt(y)*N/4n)];
const ans=pinSolve({A,S})[0];if(A.length!==11||ans.length!==8)throw Error("pinned lower");
checkBank(prev,[["15560736583","10840070979"],["11208954427","15048637243"],["15279684769","10544861802"],["9994077635","16121764324"],["16493990936","12705512990"],["12662234593","16550365937"],["14340648967","9517371620"],["13062557779","10448588079"]],R,bit);
}
```
