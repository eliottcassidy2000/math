# One longer frontier tape changes the prime-wheel hypergraph

Let A and B be the two oriented span-292 cap-ten reference tapes, and let C be [Nemenyi's explicit span-294 rival](https://github.com/eliottcassidy2000/math/blob/2aaeb43e4edacaaeddb01c2dc2cd5fd5a5f515f3/research/nemenyi-gilbreath-span-threshold-first-new-ambiguity-fourteen.md). Include each reflection, a,b,c. A mixed triple uses at least one of A,B,a,b and at least one of C,c. Among mixed triples the exact smallest first-to-last start separation allowed by all pairwise wheels is **19,914,272,250**. Only one ordered configuration attains it: (a,C,c) with middle start at **5,368,796,062**. The joint wheel rules it out at **41 and 59**.

The exact joint minimum is **115,635,680,664**, attained by six triples. All six have exactly one long tape. In the order (first, middle, last; displacement of middle) they are:
```
a c A   37,538,608,980
a C A   78,097,071,682
a c B   37,538,608,980
a C B   46,864,069,882
b c A   68,771,610,780
b C A   78,097,071,682
```
This is smaller than the [old-only joint cutoff](https://github.com/eliottcassidy2000/math/blob/42ccc7344c852dc44f1ae4a25656e5116785b81c/research/littlewood-gilbreath-three-frontier-blocks-hypergraph-gate.md), 271,727,115,660; it concerns a *different* family. If three actual mixed windows start above 139, their separation cannot be below the new joint minimum. The sharp configurations here are congruence admissible, not observed consecutive-prime occurrences.

## Why the test is exhaustive

For a pair of types enumerate the residue classes of their positive displacement on the wheel through 23, by CRT. Unlike the two old tapes, the long tape need not force a single residue at each small prime, so keep **all** classes passing the union test. Enumerate representative displacements in each class through the joint cutoff, discarding full wheels at higher primes. Where the windows overlap, their occupied positions in the shared interval must agree; this is automatic for disjoint windows, and no sharp configuration overlaps. Process first-to-last pair events in increasing last start, and test earlier events as the middle start. Demand the middle-to-last pair for both scans, and the full translated union for the joint scan. At most 141 positions can be marked, so primes through 139 are enough. For an actual start above 139, a full wheel would contain a composite mark. The replay uses the prior old-only upper cutoff as a finite limit (405 pair events before the earlier-stop rule); since the new minima lie below that bound the proof needs nothing above it.

The [pair-anchor separation](https://github.com/eliottcassidy2000/math/blob/710e52df279667f14e4a892ba0c1e018a414f46a/research/littlewood-gilbreath-frontier-actual-anchor-separation-and-triplets.md) supplies the original CRT compression; the [mod-7 ternary Helly failure](https://github.com/eliottcassidy2000/math/commit/b520b79d1d29dce7e37105e7e508e4c3b37a4952) is a smaller example of pairwise feasibility failing to compose; and the [complete 47-fence screen](https://github.com/eliottcassidy2000/math/blob/98eb27ca0ec7b84e386367d529c80b1ba3937c02/research/weil-gilbreath-span294-unique-47-fence-exclusion.md) shows the gap between marked admissibility and certifying a window including its composite holes. None of those tests substitutes for this simultaneous union.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const P=Array.from({length:140},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const H=P.map(p=>X.map(O=>Array.from({length:p},(_,h)=>O.reduce((m,x)=>m|1n<<BigInt((x+h)%p),0n))));
const F=P.map(p=>(1n<<BigInt(p))-1n), M=223092870,cap=271727115660;
const ok=(i,j,s,k=-1,t=0)=>!P.some((p,a)=>(H[a][i][0]|H[a][j][s%p]|(k<0?0n:H[a][k][t%p]))===F[a]);
function res(i,j){
 let a=[0],m=1;
 for(let z=0;P[z]<=23;z++){
  const p=P[z],tmp=[];
  for(const old of a)for(let n=0;n<p;n++){const k=old+n*m;
   if((H[z][i][0]|H[z][j][k%p])!==F[z])tmp.push(k);}
  a=tmp;m*=p;
 }
 return a;
}
const adj=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const arr=[];
 for(const a of res(i,j))for(let h=a||M;h<=cap;h+=M)if(ok(i,j,h)){
  const v=X[i].at(-1);
  if(h<=v&&String(X[i].filter(x=>x>=h))!==String(X[j].map(x=>x+h).filter(x=>x<=v)))continue;
  arr.push(h);
 }
 adj.push(arr);
}
const events=adj.flatMap((s,v)=>s.map(h=>({i:v/6|0,j:v%6,h}))).sort((a,b)=>a.h-b.h);
const S={pair:[],full:[]}, hist=Array.from({length:6},()=>[]),sets=adj.map(a=>new Set(a));
const long=i=>+(i%3===2);
for(const {i,j,h} of events){
 if(S.full.length&&h>S.full[0].h)break;
 for(const q of hist[i]){
  const c=long(i)+long(q.j)+long(j);
  if(!c||c===3||q.h>=h||!sets[q.j*6+j].has(h-q.h))continue;
  if(!S.pair.length||h===S.pair[0].h)S.pair.push({i,j:q.j,k:j,s:q.h,h,blocked:P.filter((p,a)=>(H[a][i][0]|H[a][q.j][q.h%p]|H[a][j][h%p])===F[a])});
  if((!S.full.length||h===S.full[0].h)&&ok(i,q.j,q.h,j,h))S.full.push({i,j:q.j,k:j,s:q.h,h});
 }
 hist[i].push({j,h});
}
if(events.length!==405||S.pair.length!==1||S.pair[0].h!==19914272250||
 String(S.pair[0].blocked)!=="41,59"||S.full.length!==6||
 S.full.some(t=>t.h!==115635680664||long(t.i)+long(t.j)+long(t.k)!==1))
 throw Error("mixed frontier census");
```
