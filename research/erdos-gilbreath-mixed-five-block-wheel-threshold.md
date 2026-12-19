# Mixed Gilbreath frontier: exact five-block threshold and first five-way failure

**Finite exact, not a prime-occurrence claim.** Use the four original span-292 tapes A, B and their reflections a, b, and the two span-294 tapes C, c from the [mixed four-block census](https://github.com/eliottcassidy2000/math/blob/9ddc17122e072151a2fbef45c556f7ea06118116/research/gilbreath-mixed-four-block-eight-prime-test-bank.md). A mixed five-tuple has at least one tape of each width. Spread throughout this note is last start minus first start, not full footprint.

| Test | First spread | Number at that spread |
|---|---:|---:|
| All ten triple wheels admissible | 1,011,993,697,958 | 4 |
| All five quadruple wheels admissible but full wheel fails | 4,347,128,657,998 | 1 |
| Full wheel admissible | 4,960,857,143,368 | 1 |

The first false positive is `A,c,A,B,C`, at offsets `0, 668594764206, 2849342135640, 3357770786370, 4347128657998`. It fills exactly the 61- and 73-wheels. Modulo 61 its tapes have private residue sets {56}, {54}, {24}, {49}, {9}, respectively. Thus each four-tape deletion reopens a residue on that wheel, but those five independent deletion checks cannot supply a phase for the union. Modulo 73 the respective private sets are {60}, {14,25,48}, {13,17,26}, {3,71}, {4}.

The first admissible five is `B,c,C,a,C`, at offsets `0, 248064704256, 3912766840108, 4668144730746, 4960857143368`. That is a CRT witness that no individual prime sees every marked residue, not a witness of simultaneous primality or of adjacency. Up to spread eight trillion, 3,104 further-order candidates pass every triple but fail a quadruple, 42 pass every quadruple but fail the union, and 82 pass the union. These classes are disjoint. This extends the [four-original-tape eight-trillion fence](https://github.com/eliottcassidy2000/math/blob/ff510edc624e3a79f2e5e0836c9b549cb85273c5/research/erdos-gilbreath-four-block-packing-and-five-block-fence.md): adding span 294 changes a five-block impossibility into a sharp conditional packing threshold.

**Actual primes.** For first start greater than 233, any wheel failure is fatal: one of the marked sites is a proper multiple of a prime at most 233. Hence any actual set of five mixed blocks with first start greater than 233 has start spread at least 4,960,857,143,368. Separately the [all-phase span-294 exclusion through 10^24](https://github.com/eliottcassidy2000/math/blob/a5d91606bdbcc977f6c079f57b86d79c1937c99d/research/littlewood-gilbreath-span294-all-phase-exclusion-through-10e24.md) already rules out actual mixed configurations whenever their long-tape start lies in that range. No new claim about occurrence above that range. An adjacency fence requires adding the unmarked inter-prime holes as constraints, as in the [shared 131-fence on a specified quadruple](https://github.com/eliottcassidy2000/abstract-structures/blob/114d6091bb3804622725b77390d62db60b9203b8/concepts/local-update-global-read/gilbreath-first-mixed-quad-shared-fence-131.md).

## Exact replay and completeness

Lift all allowable pair displacements modulo 23# through the span cap, then test every remaining possible pair prime and literal equality on overlaps. Every valid tuple is among the anchored pair lists of its first tape. For each last start and three strictly increasing interior starts we test the remaining pair edges and all ten triples, then all five quadruples, then the union. A k-tuple has at most 47k residues, so primes larger than 47k cannot block. The full five test includes every prime through 233. Bitwise residue sets and all displacement arithmetic below are exact, with displacements below 2^53.

```js
const result=(()=>{
const CAP=8000000000000;
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const P=Array.from({length:234},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const H=P.map(p=>X.map(O=>Array.from({length:p},(_,h)=>O.reduce((m,x)=>m|1n<<BigInt((x+h)%p),0n))));
const F=P.map(p=>(1n<<BigInt(p))-1n), M=223092870,cap=CAP;
const ok=(i,j,s,k=-1,t=0)=>!P.some((p,a)=>p<=(k<0?94:141)&&(H[a][i][0]|H[a][j][s%p]|(k<0?0n:H[a][k][t%p]))===F[a]);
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
const L=X.map((_,i)=>X.flatMap((_,j)=>adj[6*i+j].map(h=>({j,h}))).sort((a,b)=>a.h-b.h));
const E=adj.map(a=>new Set(a)); const pair=(u,v)=>E[6*u.j+v.j].has(v.h-u.h);
const bad=(i,z)=>P.filter((p,r)=>{if(p>47*(z.length+1))return false;let q=H[r][i][0];for(const u of z)q|=H[r][u.j][u.h%p];return q===F[r];});

const count=[0,0,0], ex=[null,null,null], lo=[Infinity,Infinity,Infinity];
for(let i=0;i<6;i++)for(let k=0;k<L[i].length;k++){
 const d=L[i][k];
 const Z=L[i].slice(0,k).filter(a=>a.h<d.h&&pair(a,d)&&ok(i,a.j,a.h,d.j,d.h));
 for(let b=1;b<Z.length;b++)for(let a=0;a<b;a++){
  const u=Z[a], v=Z[b]; if(u.h>=v.h||!pair(u,v)||!ok(i,u.j,u.h,v.j,v.h)||!ok(u.j,v.j,v.h-u.h,d.j,d.h-u.h))continue;
  for(let c=b+1;c<Z.length;c++){
   const w=Z[c], Y=[u,v,w,d], sites=[{h:0,j:i},...Y];
   const n=sites.filter(x=>x.j%3===2).length;
   if(!n||n===5||w.h<=v.h||!pair(u,w)||!pair(v,w))continue;
   if(!ok(i,u.j,u.h,w.j,w.h)||!ok(i,v.j,v.h,w.j,w.h)||!ok(u.j,v.j,v.h-u.h,w.j,w.h-u.h)||!ok(u.j,w.j,w.h-u.h,d.j,d.h-u.h)||!ok(v.j,w.j,w.h-v.h,d.j,d.h-v.h))continue;
   let allFour=true;
   for(let r=0;r<5;r++){const g=sites.filter((_,j)=>j!==r),f=g.shift();if(bad(f.j,g.map(x=>({j:x.j,h:x.h-f.h}))).length){allFour=false;break}}
   let B=allFour?bad(i,Y):[], slot=!allFour?0:B.length?1:2;
   count[slot]++;if(d.h<lo[slot]){lo[slot]=d.h;ex[slot]=[];}if(d.h===lo[slot])ex[slot].push([sites.map(x=>x.j),sites.map(x=>x.h),B]);
  }
 }
}
return {count,lo,ex,pairs:L.reduce((s,x)=>s+x.length,0)};
})();
if(result.pairs!==14010 || result.count.join()!=="3104,42,82" ||
 result.lo.join()!=="1011993697958,4347128657998,4960857143368" ||
 result.ex.map(a=>a.length).join()!=="4,1,1" ||
 result.ex[1][0][2].join()!=="61,73") throw Error("wheel census");
console.log(result);
```
