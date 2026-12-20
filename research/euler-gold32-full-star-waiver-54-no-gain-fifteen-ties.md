# Gold32 at 54 full-star waivers: no gain, fifteen optima

At 53 waivers a fixed full 18-plane star has a unique optimum with nine exterior planes, total 27. The [through-53 replay](https://github.com/eliottcassidy2000/math/blob/0d30625907366a23054abcd5552a52885c5f5160/research/elliptic-gold32-full-star-forced-replacement-49-51.md) extends to 54: the optimum remains **27**, but the number of maximizing families per fixed star rises from one to **15**. Exactly one of those is the previous optimum. Of the fourteen new ties, three retain eight of its nine exterior planes; eleven retain none. The eleven share respectively 1, 2, 3, or 4 exterior waiver names with the 53 optimum in counts 1, 2, 3, 5. The three near replacements share thirteen.

Thus allowing one further waiver does not let any tenth exterior plane in, but it exposes an entirely new set of optima, most with no common exterior plane. The exact closure visits 331,012 named unions. This is conditional on retaining the same full star and does not bound unrestricted families.

```js
const got=(()=>{
const actual=(()=>{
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

const f=1141, X=E.map((e,i)=>e.includes(f)?i:-1).filter(i=>i>=0);
const mates=new Set(maps.map(m=>X.map(i=>m[i]).sort((a,b)=>a-b).join(",")));
if(L.filter(f=>E.filter(e=>e.includes(f)).length===18).length!==10||X.length!==18||mates.size!==10||maps.some(m=>X.map(i=>m[i]).some(i=>i===undefined)))throw Error("full-star orbit");
const base=X.reduce((u,i)=>u|badset[i],0n),y=E.map((e,i)=>[i,badset[i]&~base]).filter(([i,d])=>d&&pop(d)<=15);
const cap={},Q=[0n],seen=new Set(Q);
for(let j=0;j<Q.length;j++){
 const u=Q[j],d=pop(u),x=y.filter(([i,v])=>(v&u)===v).map(([i])=>i);
 for(let k=Math.max(d,7);k<=15;k++){
  if(!cap[k]||cap[k][0].x.length<x.length)cap[k]=[];
  if(!cap[k].length||cap[k][0].x.length===x.length)cap[k].push({x,u:u.toString()});
 }
 for(const [,v] of y){const w=u|v;if(pop(w)<=15&&!seen.has(w)){seen.add(w);Q.push(w);}}
}
for(const k in cap)cap[k]=[...new Map(cap[k].map(q=>[q.x.join(","),q])).values()];
const near={};for(let k=7;k<15;k++){
 let T={};for(const a of cap[k])for(const b of cap[k+1]){
 let h=a.x.filter(i=>b.x.includes(i)).length,j=pop(BigInt(a.u)&BigInt(b.u));const key=h+"/"+j;T[key]=(T[key]||0)+1;
 }near[k]=T;
}
return {n:Q.length, counts:Object.entries(cap).map(([k,v])=>[+k,v[0].x.length,v.length]), steps:[near[9],near[10],near[11],near[12],near[13],near[14]], sample:cap[15][0].x.map(i=>E[i])};
})();
return actual;
})();
if(JSON.stringify(got)!=="{\"n\":331012,\"counts\":[[7,3,1],[8,3,21],[9,4,4],[10,5,1],[11,6,1],[12,7,1],[13,8,1],[14,9,1],[15,9,15]],\"steps\":[{\"0/2\":1,\"4/9\":1,\"1/4\":1,\"2/6\":1},{\"4/9\":1},{\"6/11\":1},{\"0/3\":1},{\"8/13\":1},{\"8/13\":3,\"9/14\":1,\"0/3\":3,\"0/4\":5,\"0/2\":2,\"0/1\":1}],\"sample\":[[1039,1480,455],[1081,1480,497],[1419,1778,889],[1431,1480,95],[1441,1480,105],[1480,1671,847],[1480,1789,821],[1480,1823,727],[1480,1875,667]]}")throw Error("frontier");
```
