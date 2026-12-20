# At 27 waivers the Gold32 capacity jumps from four planes to six

Extend the [optimal-plane frontier through 24](https://github.com/eliottcassidy2000/math/blob/0f592ed44ca1ca2aa0a14efd90b8e2390f078101/research/elliptic-gold32-optimal-plane-waiver-frontier.md), keeping the same 410 optimal planes and their actual bad-set unions.

    waived words     maximum planes     maximizing families
    25               4                  110
    26               4                  350
    27               6                   40

There is no budget with maximum exactly five. All forty six-plane families have exactly one nonzero shared dual form, and this form has Walsh score −12 in each plane, never −10. For example the common form 1202 can be paired with 1027, 1039, 1183, 1539, 1551 and 1683, whose six planes have a 27-word union. The shared form is discovered from the full union-constrained search, not imposed beforehand.

```js
const a=(()=>{
const cap=(()=>{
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
const Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};

for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}

let cap=[];
for(let K=25;K<=27;K++){
 const adj=E.map((_,i)=>E.map((_,j)=>j>i&&pop(badset[i]|badset[j])<=K?j:-1).filter(j=>j>=0));
 let mx=0,count=0,best;
 function go(S,T,U){if(S.length>mx){mx=S.length;count=0;best={S:S.map(i=>E[i]),u:pop(U)}}if(S.length===mx)count++;for(let i=0;i<T.length;i++){if(S.length+T.length-i<mx)break;let j=T[i],V=U|badset[j];if(pop(V)>K)continue;let A=new Set(adj[j]);go([...S,j],T.slice(i+1).filter(k=>A.has(k)),V);}}
 go([],E.map((_,i)=>i),0n);cap.push({K,mx,count,best});
}
return cap;
})();
return cap;
})();
if(String(a.map(x=>x.mx))!=="4,4,6"||String(a.map(x=>x.count))!=="110,350,40")throw Error("frontier");
const b=(()=>{
const cap=(()=>{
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
const Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};

for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}

let cap=[];
for(let K=27;K<=27;K++){
 const adj=E.map((_,i)=>E.map((_,j)=>j>i&&pop(badset[i]|badset[j])<=K?j:-1).filter(j=>j>=0));
 let mx=0,count=0,best,all=[];
 function go(S,T,U){if(S.length>mx){mx=S.length;count=0;all=[];best={S:S.map(i=>E[i]),u:pop(U)}}if(S.length===mx){count++;all.push(S.map(i=>E[i]));}for(let i=0;i<T.length;i++){if(S.length+T.length-i<mx)break;let j=T[i],V=U|badset[j];if(pop(V)>K)continue;let A=new Set(adj[j]);go([...S,j],T.slice(i+1).filter(k=>A.has(k)),V);}}
 go([],E.map((_,i)=>i),0n);cap.push({K,mx,count,best,all});
}
return cap;
})();
return cap;
})();
if(b[0].all.length!==40||b[0].all.some(T=>{
 const F=T[0].filter(f=>T.every(t=>t.includes(f)));
 return F.length!==1||T.some(t=>t[2]===F[0]);
}))throw Error("common minimum");
```

Only the optimal Gold32 planes are in scope; this is not a bound for unrestricted elliptic trace banks.
