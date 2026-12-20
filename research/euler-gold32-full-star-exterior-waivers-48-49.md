# At 49 waivers every maximizing full-star family has a second center

Extending the [full-star exterior frontier](https://github.com/eliottcassidy2000/math/blob/7b499d0849f0de2177f7a34a015b8f61bca04328/research/elliptic-gold32-full-star-exterior-waiver-42.md) by two budgets gives:

    waivers     max planes retaining an 18-star     maximizing families
      48                     22                              40
      49                     23                              10

At 49 each of the ten original centers supplies one family. Four of its five exterior planes share a second minimum-score form; the remaining exterior plane does not contain it. The ten second centers are distinct and none is one of the original full-star centers. For example the star at 1141 uses exterior planes (1039,1338,309), (1183,1338,421), (1307,1338,33), (1338,1419,177) and (1574,1661,91). The secondary center is 1338.

The search keeps actual unions on the exterior of the original 39-point slice. It makes no common-form assumption on the added planes. These thresholds hold when the original star is retained; they provide lower bounds, not upper bounds, when it is not.

```js
const out=(()=>{
const ans=(()=>{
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



let stats={},mins={};
for(const f of L) {
 const A=E.map((a,i)=>a.includes(f)?i:-1).filter(i=>i>=0);
 if(A.length!==18)continue;
 let U=A.reduce((z,i)=>z|badset[i],0n);
 if(pop(U)!==39)throw Error();
 for(let j=0;j<E.length;j++)if(!E[j].includes(f)){
   const k=pop(badset[j]&~U);stats[k]=(stats[k]||0)+1;
   if(!(k in mins))mins[k]=[f,E[j]];
 }
}
return {stats,mins};
})();
const ans2=(()=>{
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



const out={};for(let K=48;K<=49;K++){let max=0, families=new Map();let centers={};
for(const f of L){
const I=E.map((e,i)=>e.includes(f)?i:-1).filter(i=>i>=0);
if(I.length!==18)continue;
const U=I.reduce((s,i)=>s|badset[i],0n);
const Z=E.map((e,i)=>[i,badset[i]&~U]).filter(([i,v])=>v&&pop(v)<=K-39);
const S=new Set(["0"]);const Q=[0n];let best=0,n=0;
for(let a=0;a<Q.length;a++){
 const v=Q[a], J=Z.filter(([i,z])=>(z&v)===z).map(([i])=>i), size=J.length+18;
 if(size>=max){if(size>max){max=size;families.clear();} const L=[...I,...J].sort((i,j)=>i-j);families.set(L.join(","),[f,J.map(i=>E[i])]);}
 for(const [,z] of Z){const w=v|z;if(pop(w)<=K-39&&!S.has(String(w))){S.add(String(w));Q.push(w);}}
}
}
out[K]=[max,families.size,[...families.values()]];}
return out;
})();
return ans2;
})();
if(String(out[48].slice(0,2))!=="22,40"||String(out[49].slice(0,2))!=="23,10")throw Error("frontier");
const first=new Set(),second=new Set();
for(const [f,L] of out[49][2]){
 first.add(f);const cnt=new Map();
 for(const A of L)for(const a of A.slice(0,2))cnt.set(a,(cnt.get(a)??0)+1);
 const F=[...cnt].filter(([a,n])=>n>=4);
 if(F.length!==1||F[0][1]!==4)throw Error("secondary center");
 second.add(F[0][0]);
}
if(first.size!==10||second.size!==10||[...second].some(x=>first.has(x)))throw Error("center sets");
console.log(out[48].slice(0,2),out[49].slice(0,2));
```
