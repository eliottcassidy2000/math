# One false winning-shell report costs five more monotone precision reads

[Littlewood's six-read result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e84eb42064d864b25943878d60471cfb7447c300/sources/littlewood-eisenstein-mixed-depth-six-read-winning-shell.md) concerns perfectly truthful reports. Use the same geometry and allow adversarial bit flips and/or located erasures.

**Task and result.** Query the starting phase, then increment one of the two marked depths by exactly one between reads. Output a *previously queried depth that really wins*, not necessarily a report of 1. An erased read still counts as a query and its depth can be certified by other reports. The worst-case budgets are exactly:

| False bits allowed | Located erasures allowed | Optimal feedback reads |
|---:|---:|---:|
| 0 | 0 | 6 |
| 0 | 1 | 6 |
| 0 | 2 | 9 |
| 1 | 0 | 11 |
| 1 | 1 | 12 |
| 2 | 0 | 15 |

With one lie, fixed schedules also require eleven reads; exactly 42 of the 1024 ten-step words succeed. One is AAAAABAAAA where A raises 7-adic precision and B raises 349-adic precision. A single located erasure costs nothing in this task: if the other five reads of a six-read cover are all losses, the erased depth is a guaranteed win. The distinction between *reading a win* and *certifying a winning site* matters.

## Why the exact decision search is finite and complete

With N reads, every accessible depth lies in the finite triangle i+j<N. The exact binary marker at (i,j) is membership in the translated open arc (0,arg(4+ω)). By the [common-phase endpoint test](https://github.com/eliottcassidy2000/math/blob/4f4318f01184324e0b403cdafc75425ce6dc672c/research/fermat-eisenstein-marked-height-return-words.md), each arc endpoint is distinct; a boundary phase therefore has the same truth vector as one adjacent open cell. Conversely every open cell contains actual start phases by density of a depth rail. Hence it is exact, up to the budget horizon, to represent the unknown angle by one sample from each cell. The replay orders Eisenstein angles using integer ratios and takes a positive sum of the endpoint vectors to sample an interior; there is no floating point or discretization of the actual angles.

For a transcript maintain F_j, the set of cells requiring precisely j bit errors to explain it. A non-erased report with matching-phase set V sends F_j to (F_j ∩ V) ∪ (F_(j−1) \ V). An erasure keeps F_j and decrements the erasure budget. One may stop iff their union lies entirely inside the winning arc of *one* queried point. This last common-witness test is necessary; each surviving phase having a different winning point is not a certificate. Otherwise the strategy has exactly two choices of move, and every permitted nonempty report branch must be winnable. This is a complete exact enumeration of adaptive policies; at each displayed threshold the replay accepts N and rejects N−1. For the fixed one-lie check, take every truth word and every possible transcript within Hamming distance one. A fixed schedule wins iff the bitwise intersection of all rivals of each transcript is nonzero. Early stopping does not change this fixed-path criterion.

Only the scalar shell choice is at issue. The calculation does not optimize the projective basis under faulty local data, recover the pinned coefficient, or show an absolute-shtuka construction.

```js
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d],inv=([a,b])=>[a-b,-b];
const turn=[1n,1n],one=[1n,0n],alpha=[3n,1n],beta=inv([17n,-3n]),ell=[4n,1n];
function reduce(z){for(let j=0;j<6;j++,z=mul(z,turn))if(z[0]>z[1]&&z[1]>=0n)return z;throw Error("zero");}
const angleCompare=(a,b)=>{let d=a[1]*b[0]-a[0]*b[1];return d<0n?-1:d>0n?1:0;};
const rs=(a,b)=>reduce(mul(a,b));
function words(z,N){
 let p=one,A=[];for(let i=0;i<N;i++,p=rs(p,z))A.push(p);return A;
}
function unique(A){return A.sort(angleCompare).filter((p,i)=>!i||angleCompare(p,A[i-1]));}
function certificate(z,K){
 const P=words(z,K+1),A=[one,ell];
 for(const p of P.slice(1))for(const q of [reduce(inv(p)),rs(ell,inv(p))])if(angleCompare(q,one)>0&&angleCompare(q,ell)<0)A.push(q);
 const U=unique(A),R=[];
 for(let i=0;i+1<U.length;i++){
   const a=U[i],b=U[i+1],x=[a[0]+b[0],a[1]+b[1]];
   const n=P.findIndex((p,n)=>n>0&&angleCompare(rs(x,p),ell)<0);
   if(n<1)throw Error("uncovered return");
   if(R.at(-1)?.n===n)R.at(-1).end=b;else R.push({n,begin:a,end:b});
 }
 for(let n=1;n<K;n++){
   const u=unique(words(z,n));
   const count=u.filter((x,i)=>angleCompare(rs(u[(i+1)%n],inv(x)),ell)>0).length;
   if(n>1&&!count)throw Error("earlier coverage");
 }
 const q=unique(words(z,K));if(q.some((x,i)=>angleCompare(rs(q[(i+1)%K],inv(x)),ell)>0))throw Error("coverage");
 return R;
}


function game(N,t=1,e=0){
 const aa=words(alpha,N),bb=words(inv(beta),N);
 const Z=aa.map((a,i)=>bb.slice(0,N-i).map(b=>rs(a,b)));
 const ends=unique(Z.flat().flatMap(z=>[reduce(inv(z)),rs(ell,inv(z))]));
 const phase=ends.map((a,i)=>{const b=ends[i+1]??turn;return reduce([a[0]+b[0],a[1]+b[1]]);});
 const full=(1n<<BigInt(phase.length))-1n;
 const M=Z.map(r=>r.map(z=>phase.reduce((b,x,i)=>{const p=rs(x,z);return b|((angleCompare(p,one)>0&&angleCompare(p,ell)<0)?1n<<BigInt(i):0n);},0n)));
 function next(F,V){return F.map((x,i)=>(x&V)|(i?(F[i-1]&~V):0n));}
 let count=0, memo=new Map();
 function walk(i,j,F,e,P,read){
  count++;
  let U=F.reduce((x,y)=>x|y);if(U===0n||read.some(G=>!(U&~G)))return true;
  if(i+j===N-1)return false;
  let k=[P,e,...F].join(":");
  if(memo.has(k))return memo.get(k);
  for(let h=0;h<2;h++){
    let ii=i+(h===0),jj=j+(h===1),W=M[ii][jj],R=[...read,W];
    if(walk(ii,jj,next(F,W),e,P+h,R)&&walk(ii,jj,next(F,full^W),e,P+h,R)&&(!e||walk(ii,jj,F,e-1,P+h,R))) {memo.set(k,true);return true;}
  }
  memo.set(k,false);return false;
 }
 const G=M[0][0], R=[G],F=Array.from({length:t+1},(_,i)=>i?0n:full);
 return {N,t,e,ok:walk(0,0,next(F,G),e,"",R)&&walk(0,0,next(F,full^G),e,"",R)&&(!e||walk(0,0,F,e-1,"",R)),count};
}

function fixed(N){
 let winners=[], m=(1<<N)-1;
 function walk(w,coords){
  if(w.length<N-1){walk(w+"A",[...coords,rs(coords.at(-1),alpha)]);walk(w+"B",[...coords,rs(coords.at(-1),inv(beta))]);return;}
  const E=unique(coords.flatMap(z=>[reduce(inv(z)),rs(ell,inv(z))]));
  const P=E.map((x,i)=>{const y=E[i+1]??turn;return reduce([x[0]+y[0],x[1]+y[1]]);});
  const lang=new Set(P.map(x=>coords.reduce((a,z,i)=>a|(angleCompare(rs(x,z),ell)<0?1<<i:0),0)));
  const sym=new Map();let fail=false;
  for(const x of lang){
   for(let j=-1;j<N;j++){
    const y=j<0?x:x^(1<<j);
    const d=(sym.get(y)??m)&x;
    if(!d){fail=true;break;}sym.set(y,d);
   }
   if(fail)break;
  }
  if(!fail)winners.push(w);
 }
 walk("",[one]);return winners;
}

for(const [t,e,k] of [[0,0,6],[0,1,6],[0,2,9],[1,0,11],[1,1,12],[2,0,15]]){
 if(game(k-1,t,e).ok||!game(k,t,e).ok)throw Error("wrong adaptive threshold");
}
const F=fixed(11);
if(fixed(10).length||F.length!==42||!F.includes("AAAAABAAAA"))throw Error("wrong fixed threshold");
```
