# The 68-gap extremal tapes have a nine-switch core and two independent endpoint bits

Starting from [Gauss's 3,904 words](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) and [the six forced start classes](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md), delete the first and last gap. In each short chamber, **the same 416 inner words** occur at all four start/end corners. They are not merely equinumerous. The two endpoint gap changes commute freely and give an actual square of admissible states on top of each inner word. In each isolated long chamber there are 288 inner words instead. The two reflected chamber pairs give 2·4·416+2·288=3904.

Every inner word has **58 compulsory prime offsets and nine disjoint two-point choices**, relative to its first retained mark. In a short chamber the core span is 576; in a long chamber it is 612. Number switch pairs from left to right and put bit 0 for the lower offset and bit 1 for the upper. This gives a compact exact encoding:

| Representative chamber | Nine offset pairs | Forbidden partial assignments |
|---|---|---|
| Short, start 35612371, span 588 | (6,10), (36,40), (72,76), (106,114), (196,204), (276,280), (390,394), (492,496), (510,514) | (3,4,8)=(0,0,0) or (3,6,8)=(0,1,0) |
| Long, start 84228701, span 632 | (2,6), (96,104), (110,114), (176,180), (320,324), (332,336), (422,426), (552,560), (596,600) | (1,2)=(0,0), (2,3)=(0,1), or (2,8)=(0,1) |

Check every one of the 512 choices: in the short chamber all are legitimate gap words, with exactly 96 failing the prime-29 wheel. In the long chamber 128 choices fail the gap alphabet, and a further 96 fail the prime-31 wheel. All others satisfy the relevant wheels. In the short chamber, the endpoint gap pairs in **half-gap units** are `(3 or 7, 3 or 5)`; reflection gives `(3 or 5, 3 or 7)`. Reflection also gives the other long chamber and reverses the list of physical marks.

This is the concrete prime-word counterpart of an independent bridge tail: the [Gold-32 register free-coordinate shuffle](https://github.com/eliottcassidy2000/math/blob/aa775b8eecba14e4222788a9f343c8556d817361/research/weil-elliptic-gold32-convex-hull-and-geodesic-retention.md) motivates testing whether endpoint changes preserve the entire core, not just its count. [Hardy's switch components](https://github.com/eliottcassidy2000/math/blob/1c5c8d88ceb4f9e1db1776431661ca7260b39c0d/research/hardy-gilbreath-68-gap-word-switch-components.md) concern adjacent gap swaps; the new square compares a different move, adding or removing an endpoint gap while translating the start so that the internal marks stay fixed. The [atlas named CRT holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) explain why the two prime filters need explicit named assignments. These are admissible tapes, not observed consecutive-prime runs; in a real tape the unchosen member of each pair inside the core would also have to be composite.

## Exact replay

The first block is the published path enumeration with the actual word list retained. The second checks equality of entire core lists at the four corners and audits the switch clauses against each named modular and gap test.

```js
const wheel=(()=>{
const P=[3,5,7,11,13,17,19],M=P.reduce((a,b)=>a*b,1),gaps=[1,3,5,7],A=new Uint8Array(M).fill(1);
for(const p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
let cut=-1;for(let j=0;j<M;j++)if([0,1,2,3,4,5,6].every(i=>!A[(j+i)%M])){cut=(j+7)%M;break;}
const D=new Int16Array(M),Q=[29,31,37,41,43,47,53,59,61,67,71,73,79,83],full=Q.map(p=>(1n<<BigInt(p))-1n);
let mx=0,all=[],W=new Set, fail={},tries=0;
for(let r=0;r<23;r++){
 D.fill(-1);let E=[],max=0;
 for(let i=0,j=cut,q=(cut+r*M)%23;i<M;i++){
  if(A[j]&&q!==11){
   let b=0;for(const h of gaps)if(i>=h&&D[i-h]>=0)b=Math.max(b,1+D[i-h]);D[i]=b;
   if(b>max){max=b;E=[];}if(b===max)E.push(i);
  }
  if(++j===M)j=0;if(++q===23)q=0;
 }
 if(max>mx)mx=max;
 all.push({r,max,E:E.length});
 if(max===68){function bt(i,t){
   if(!D[i]){tries++;const word=[...t].reverse(), mask=Q.map(()=>1n);let x=0;for(const h of word){x+=h;Q.forEach((p,j)=>mask[j]|=1n<<BigInt(x%p));}
    const z=mask.findIndex((b,j)=>b===full[j]);if(z<0)W.add(word.join(","));else fail[Q[z]]=(fail[Q[z]]||0)+1;return;}
   for(const h of gaps)if(i>=h&&D[i-h]===D[i]-1){t.push(h);bt(i-h,t);t.pop();}
 }for(const i of E)bt(i,[]);}

}
return {M,cut,mx,all,W:W.size,words:[...W],first:[...W][0],fail,tries};
})();
const phase=wheel.all.map(x=>x.max).join(",");
if(wheel.cut!==8||wheel.mx!==68||wheel.W!==3904||wheel.tries!==4864||wheel.fail[29]!==768||wheel.fail[31]!==192||phase!=="63,66,63,68,61,67,63,65,68,63,67,60,67,63,68,65,63,67,61,68,63,66,63")throw Error("wheel");
const P=[2,3,5,7,11,13,17,19,23], G={};
for(const q of wheel.words){
 const w=q.split(",").map(Number),A=[0];w.forEach(g=>A.push(A.at(-1)+2*g));let r=0,M=1;
 for(const p of P){
  const U=new Set(A.map(x=>x%p));let u=0;while(U.has(u))u++;
  if(U.size!==p-1)throw Error("phase");
  while((r+u)%p)r+=M;M*=p;
 }
 (G[r+","+A.at(-1)]??=[]).push(w);
}
function core(k){return [...new Set(G[k].map(w=>w.slice(1,-1).join()))].sort();}
for(const K of [["35612371,588","35612363,596","35612371,592","35612363,600"],
 ["187479911,588","187479907,592","187479911,596","187479907,600"]]){
 const a=core(K[0]);if(a.length!==416||K.some(k=>String(core(k))!==String(a)))throw Error("cores");
}
const WANT=[["35612371,588",[[140,0],[164,32]],{valid:416,29:96}],
 ["84228701,632",[[3,0],[6,4],[130,128]],{valid:288,31:96,gap:128}]];
for(const [key,clauses,expect] of WANT){
 const A=core(key).map(w=>{const z=[0];for(const g of w.split(","))z.push(z.at(-1)+2*+g);return new Set(z);});
 const U=[...new Set(A.flatMap(w=>[...w]))].sort((a,b)=>a-b);
 const F=U.filter(x=>A.every(w=>w.has(x))), O=U.filter(x=>!F.includes(x)), pairs=[];
 for(const x of O)if(!pairs.some(t=>t.includes(x))){
  const y=O.filter(z=>A.every(w=>w.has(x)!==w.has(z)));if(y.length!==1)throw Error("pair");
  pairs.push([x,y[0]]);
 }
 const m=A[0].size, span=Math.max(...U), w=G[key][0],report={};
 if(F.length!==58||pairs.length!==9||m!==67)throw Error("core counts");
 const V=new Set(A.map(t=>pairs.reduce((u,[x,y],i)=>u|((+t.has(y))<<i),0)));
 for(let t=0;t<512;t++){
  const z=[-2*w[0],...F,...pairs.map((p,i)=>p[t>>i&1]),span+2*w.at(-1)].sort((a,b)=>a-b);
  let v="valid";if(z.slice(1).some((x,i)=>![2,6,10,14].includes(x-z[i])))v="gap";
  else for(const p of [...P,29,31,37,41,43,47,53,59,61,67])
   if(new Set(z.map(x=>(x%p+p)%p)).size===p){v=String(p);break;}
  report[v]=(report[v]||0)+1;
  if((v==="valid")!==V.has(t)||V.has(t)===clauses.some(([m,x])=>(t&m)===x))throw Error("switch");
 }
 if(Object.keys(report).length!==Object.keys(expect).length||Object.keys(expect).some(k=>expect[k]!==report[k]))throw Error("reasons");
 console.log(key,pairs,report);
}
```
