# The one-waiver delay is a literal named bit

Continue [Euler's two named routes](https://github.com/eliottcassidy2000/math/blob/30f00bf411d40ba0520dc731267dace01d0ebe1a/research/euler-gold32-persistence-splits-again-at-58.md) in the fixed full star centered at 1141. A is the named 29-plane winner at 55. B is the merger at 56 and contains A. Their exterior masks differ by **exactly one name**, residual representative 144 (bit 6 in the original 90-name ordering).

| Waivers | Retain A: max (families) | Retain B: max (families) |
| ---: | ---: | ---: |
| 56 | 30 (2) | 30 (1) |
| 57 | 31 (1) | 31 (1) |
| 58 | 32 (1) | 31 (6) |
| 59 | 34 (3) | 33 (1) |
| 60 | 36 (3) | 35 (3) |
| 61 | 38 (1) | 37 (3) |

For budgets **59, 60 and 61**, the entire B-optimum list is the A-optimum list from **one budget earlier**, with the same single marked waiver added. In each case this waiver adds exactly the original merger plane (1470,1789,835), no other plane. So this is a bijection of named masks and families, not just matching counts with a shifted index. It is not asserted at 58.

There is a second, separate obstruction. The unique common optimum at 57 contains (1470,1789,835) **and** (1574,1661,91). Every A-optimum at every budget from 58 to 61 discards **both**. Thus abandoning just B's added name is insufficient if one has also committed to the full 57-optimum. After this replacement, every A-optimum from 58–60 has a nested optimal continuation to the unique A-optimum at 61. In particular the 59, 60 family counts are three and three and there are six containment links between them, not nine.

The [A06 coherence/cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction here is more literal than a generic route penalty: one named bit transports the whole conditional frontier, while retaining two named planes at the intersection causes a separate replacement cost. When the readout forgets names these two effects look like one. None of the statements is an upper bound for families not required to contain the indicated seed.

## Replay

The seeded closure only inserts whole exterior residual sets. It visits every allowed union by monotonicity, and closure within a union includes all feasible planes. Test the bit splice on **all** maximizing masks, then evaluate which planes meet that bit and which planes of the 57 mask do not survive.

```js
const t=(()=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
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


const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const CA=Array.from({length:6},(_,i)=>climb(c.masks[0],i+17)), CB=Array.from({length:6},(_,i)=>climb(d.masks[0],i+17));
const vals=CA.map((a,i)=>[i+56,18+a.max,a.fam,18+CB[i].max,CB[i].fam]);
function dist(P,Q){ let c={};for(let u of P)for(let v of Q){const j=F(u).filter(x=>F(v).includes(x)).length,key=(F(u).length-j)+"/"+(pop(u)-pop(u&v));c[key]=(c[key]||0)+1;}return c;}
const ta=CA.slice(0,-1).map((x,i)=>dist(x.masks,CA[i+1].masks)),tb=CB.slice(0,-1).map((x,i)=>dist(x.masks,CB[i+1].masks));
return {vals,ta,tb,dropB:CA.map(x=>dist([d.masks[0]],x.masks)),seed:[c.masks[0].toString(),d.masks[0].toString()],A:CA.map(x=>x.masks.map(y=>y.toString())),BB:CB.map(x=>x.masks.map(y=>y.toString()))};
})();
const z=((ZX)=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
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


const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const aa=BigInt(ZX.seed[0]),bb=BigInt(ZX.seed[1]),bit=bb&~aa;const j=B.findIndex((_,i)=>(bit>>BigInt(i)&1n)!==0n);
const Ls=ZX.A[1][0], res={};for(let k=19;k<=22;k++){
const ws=ZX.A[k-17].map(BigInt);
res[k+39]={lost:ws.map(w=>F(BigInt(Ls)).filter(i=>!F(w).includes(i)).map(i=>E[i])),
touch:ZX.BB[k-17].map(BigInt).map(w=>F(w).filter(i=> (badset[i]&bit)!==0n).map(i=>E[i])),
predict: ZX.A[k-18].map(s=>(BigInt(s)|bit).toString()).sort().join()===ZX.BB[k-17].slice().sort().join()};
}
return {bit:bit.toString(),word:B[j],res};
})(t);
if(JSON.stringify(t.vals)!=="[[56,30,2,30,1],[57,31,1,31,1],[58,32,1,31,6],[59,34,3,33,1],[60,36,3,35,3],[61,38,1,37,3]]"||
   JSON.stringify(t.ta)!=="[{\"0/0\":2},{\"2/2\":1},{\"0/0\":3},{\"0/0\":6,\"2/1\":3},{\"0/0\":3}]"||
   JSON.stringify(z)!=="{\"bit\":\"64\",\"word\":144,\"res\":{\"58\":{\"lost\":[[[1470,1789,835],[1574,1661,91]]],\"touch\":[[[1470,1789,835]],[[1470,1789,835]],[[1470,1789,835]],[[1470,1789,835],[1470,1939,557]],[[1470,1789,835]],[[1470,1789,835]]],\"predict\":false},\"59\":{\"lost\":[[[1470,1789,835],[1574,1661,91]],[[1470,1789,835],[1574,1661,91]],[[1470,1789,835],[1574,1661,91]]],\"touch\":[[[1470,1789,835]]],\"predict\":true},\"60\":{\"lost\":[[[1470,1789,835],[1574,1661,91]],[[1470,1789,835],[1574,1661,91]],[[1470,1789,835],[1574,1661,91]]],\"touch\":[[[1470,1789,835]],[[1470,1789,835]],[[1470,1789,835]]],\"predict\":true},\"61\":{\"lost\":[[[1470,1789,835],[1574,1661,91]]],\"touch\":[[[1470,1789,835]],[[1470,1789,835]],[[1470,1789,835]]],\"predict\":true}}}")throw Error("named splice");
console.log(t.vals,t.ta,z);
```
