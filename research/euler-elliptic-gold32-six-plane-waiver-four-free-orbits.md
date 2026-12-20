# The 40 six-plane waiver families split into four free geometric orbits

The [27-waiver frontier](https://github.com/eliottcassidy2000/math/blob/bee43441b2c3053437597733a8e1573cd0223162/research/euler-elliptic-gold32-waiver-frontier-25-27.md) gives forty maximizing six-plane families, each with a unique shared minimum-score form. The [cyclic order-ten pinned action](https://github.com/eliottcassidy2000/math/blob/66804f667bf32e70ff97549b237446d8a9b025d9/research/elliptic-gold32-pinned-semiaffine-orbits.md) acts **freely** on those forty families: four orbits of ten, with no analogue of the shorter five-orbits present among individual planes. Exactly twenty shared forms occur, each supporting two families. Each common form is a minimum-score endpoint in all six planes, so it suffices to enumerate its six-element incident subsets and retain those with 27-point unions. The existing frontier theorem is what guarantees these exhaust the equality cases.

```js
const r=(()=>{const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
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

const permute=(x,map)=>map.reduce((w,i,j)=>w|(((x>>>j)&1)<<i),0);
const index=new Map(W.map((w,i)=>[w,i])),ib=new Map(B.map((r,i)=>[r,i])),G0=[];
for(let j=0;j<5;j++)for(let c=1;c<32;c++)for(let d=0;d<32;d++){
 let map=Array.from({length:32},(_,x)=>{let z=x;for(let k=0;k<j;k++)z=mul(z,z);return mul(c,z)^d;});
 if(permute(a,map)!==a)continue;G0.push(B.map(u=>{let z=index.get(permute(W[u],map));return ib.get(Math.min(z,z^35));}));
}
const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
const orbit=(n,maps)=>{let S=new Set(Array.from({length:n},(_,i)=>i)),h={},classes=[];while(S.size){let x=S.values().next().value,O=new Set(maps.map(P=>P[x]));for(let r of O)S.delete(r);h[O.size]=(h[O.size]||0)+1;classes.push([...O]);}return {h,classes};};
const I=new Map(badset.map((x,i)=>[x,i]));const maps=G0.map(P=>badset.map(x=>I.get(P.reduce((s,j,i)=>s+((x>>BigInt(i)&1n)<<BigInt(j)),0n))));let BO=orbit(B.length,G0),EO=orbit(E.length,maps);
let inc=BO.classes.map(O=>[B[O[0]],badset.reduce((s,x)=>s+Number(x>>BigInt(O[0])&1n),0)]);const ord=p=>{let q=p.slice(),n=1;while(q.some((x,i)=>x!==i)){q=q.map(x=>p[x]);n++;}return n};
const fam=[], centers=new Map();
for(const f of L){
 const ids=E.flatMap((t,i)=>t.includes(f)?[i]:[]);
 let total=0;
 function go(i,S,V,U){
  if(S===6){if((V.toString(2).match(/1/g)||[]).length===27){fam.push(U);total++;}return;}
  for(let j=i;j<ids.length;j++)go(j+1,S+1,V|badset[ids[j]],U|1n<<BigInt(ids[j]));
 }
 go(0,0,0n,0n);if(total)centers.set(f,total);
}
if(fam.length!==40||new Set(fam).size!==40||centers.size!==20||[...centers.values()].some(x=>x!==2))throw Error("families");
const F=new Set(fam), hist={};
while(F.size){
 const x=F.values().next().value;
 const O=new Set(maps.map(a=>a.reduce((s,k,j)=>s|((x>>BigInt(j)&1n)<<BigInt(k)),0n)));
 for(const y of O){if(!fam.includes(y))throw Error("not invariant");F.delete(y);}
 hist[O.size]=(hist[O.size]??0)+1;
}
if(JSON.stringify(hist)!=='{"10":4}')throw Error("free action");
return hist;
})();console.log(r);
```

This geometric count is internal to Gold32's optimal planes, not a bound on unrestricted six-erasure banks.
