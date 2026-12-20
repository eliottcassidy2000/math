# Gold32: global waiver census at 32–36 inside the optimal-plane block

The domain remains the 410 dual planes leaving 14 named residual words apiece. The maximization below is over arbitrary subsets of these planes, not just Euler's [centered subsets](https://github.com/eliottcassidy2000/math/blob/e7764b73e67ec749f09ba79b22951089c1b66480/research/euler-gold32-full-shared-minimum-form-waiver-frontier.md).

| Budget | Most planes | Maximizing families | Actual union sizes |
| ---: | ---: | ---: | --- |
| 32 | 9 | 40 | 20 of size 31; 20 of size 32 |
| 33 | 10 | 10 | all 33 |
| 34 | 12 | 10 | all 34 |
| 35 | 12 | 10 | all 34 |
| 36 | 14 | 20 | all 36 |

Every maximizing family has exactly one common nonzero form and its score is −12. Eleven and thirteen are skipped as a *maximum*, not as a feasible cardinality.

## Why the shorter traversal is exhaustive

Use the pinned semiaffine action on named words to permute the 410 optimal planes. Distinct planes have distinct named sets in this census (check below). In the search order put one representative of each orbit first, followed by all other planes. Any nonempty solution can be translated so it contains a representative, and then its first member is a representative. Thus it suffices to branch only from representatives at the root and expand each recorded optimum over the full group. Pair incompatibility is only a necessary prefilter. Every accepted path still uses the union of every selected named set. Starting cardinality bounds are witnessed by Euler's centered census.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);
const permute=(x,map)=>map.reduce((w,i,j)=>w|(((x>>>j)&1)<<i),0);
const index=new Map(W.map((w,i)=>[w,i])),ib=new Map(B.map((r,i)=>[r,i])),G0=[];
for(let j=0;j<5;j++)for(let c=1;c<32;c++)for(let d=0;d<32;d++){
 let map=Array.from({length:32},(_,x)=>{let z=x;for(let k=0;k<j;k++)z=mul(z,z);return mul(c,z)^d;});
 if(permute(a,map)!==a)continue;G0.push(B.map(u=>{let z=index.get(permute(W[u],map));return ib.get(Math.min(z,z^35));}));
}
const orbit=(n,maps)=>{let S=new Set(Array.from({length:n},(_,i)=>i)),h={},classes=[];while(S.size){let x=S.values().next().value,O=new Set(maps.map(P=>P[x]));for(let r of O)S.delete(r);h[O.size]=(h[O.size]||0)+1;classes.push([...O]);}return {h,classes};};
const I=new Map(badset.map((x,i)=>[x,i]));const maps=G0.map(P=>badset.map(x=>I.get(P.reduce((s,j,i)=>s+((x>>BigInt(i)&1n)<<BigInt(j)),0n))));let BO=orbit(B.length,G0),EO=orbit(E.length,maps);
function fast(K,floor){
 const reps=EO.classes.map(xx=>xx[0]), set=new Set(reps), O=[...reps,...E.map((_,i)=>i).filter(i=>!set.has(i))];
 let max=floor,r=new Map(), visits=0;
 const cost=(x,y,z)=>bc(x)+bc(y)+bc(z);
 // Static edge compatibility is a necessary condition. Prefix-union filtering remains exact.
 const P=E.map((_,i)=>Uint8Array.from(E,(_,j)=>cost(A[i]|A[j],B1[i]|B1[j],C[i]|C[j])<=K?1:0));
 function go(S,T,a,b,c){
  visits++;
  if(S.length>=max){
   if(S.length>max){max=S.length;r.clear();}
   for(let p of maps){const V=S.map(i=>p[i]).sort((i,j)=>i-j);r.set(V.join(","),V);}
  }
  for(let i=0;i<T.length;i++){
   if(S.length+T.length-i<max)break;
   const j=T[i],x=a|A[j],y=b|B1[j],z=c|C[j], R=[];
   for(let h=i+1;h<T.length;h++){
    if(S.length+1+R.length+T.length-h<max)break;
    const q=T[h];
    if(P[j][q]&&cost(x|A[q],y|B1[q],z|C[q])<=K)R.push(q);
   }
   if(S.length+1+R.length>=max)go([...S,j],R,x,y,z);
  }
 }
 for(let i=0;i<reps.length;i++){const j=O[i];go([j],O.slice(i+1).filter(q=>P[j][q]),A[j],B1[j],C[j]);}
 const common={},hist={};let witness=null;
 for(const S of r.values()){
   const key=E[S[0]].filter(f=>S.every(i=>E[i].includes(f))).map(f=>score.get(f)).join(",");common[key]=(common[key]||0)+1;
   let v=0n;for(let i of S)v|=badset[i];const k=pop(v);hist[k]=(hist[k]||0)+1;
   if(!key&&!witness)witness=S.map(i=>E[i]);
 }
 return {K,max,count:r.size,visits,common,hist,witness};
}
if(I.size!==410||maps.length!==10||EO.classes.length!==42||maps.some(p=>new Set(p).size!==410))throw Error("pinned orbits");
const targets=[[32,9,40,{"31":20,"32":20}],[33,10,10,{"33":10}],[34,12,10,{"34":10}],[35,12,10,{"34":10}],[36,14,20,{"36":20}]];
for(const [K,m,n,h] of targets) {
 const q=fast(K,m);
 if(q.max!==m||q.count!==n||q.common["-12"]!==n||JSON.stringify(q.hist)!==JSON.stringify(h)) throw Error(JSON.stringify(q));
 console.log(q);
}
```

The [full-star exterior calculation](https://github.com/eliottcassidy2000/math/blob/7b499d0849f0de2177f7a34a015b8f61bca04328/research/elliptic-gold32-full-star-exterior-waiver-42.md) is complementary: it separates the translated face read from the common-form slice. Neither calculation claims a lower bound for arbitrary six-erasure codes.
