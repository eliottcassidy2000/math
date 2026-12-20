# The 410 optimal Gold32 planes have nine distinct competitor loads

The [sharp Walsh margin](https://github.com/eliottcassidy2000/math/blob/1698d4d376245a9f2d8129acd836463c16d42b39/research/elliptic-six-erasure-gold32-walsh-blocking-margin.md) says 410 dual planes leave exactly 14 bad residual words each. Keeping the named incidences yields a different refinement: among the 90 residual competitors, **ten apiece** occur in exactly 51, 53, 57, 60, 62, 68, 69, 75 or 79 of those planes. Thus the mean incidence 574/9 does not represent any individual competitor.

There is a sharp named-vs-anonymous distinction at the 14-deletion threshold: to make any plane clean by ignoring exactly 14 competitors, the ignored set must equal that plane's entire bad set. In particular, omitting even one of its named words and replacing it with an equally frequent different word does not work. The replay below computes only the pair-incidence degrees, not whether different optimal planes leave identical complete sets. This is for the Gold32 carrier, not unrestricted six-erasure banks.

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

const fs=[...score.keys()],CT=new Uint16Array(2048);
let planes=0;
for(let i=0;i<fs.length;i++)for(let j=i+1;j<fs.length;j++){
 const f=fs[i],g=fs[j],h=f^g;
 if(Math.max(f,g)>=h||(90+score.get(f)+score.get(g)+score.get(h))/4!==14)continue;
 planes++;for(const u of B)if(!(pc(f&u)%2||pc(g&u)%2))CT[u]++;
}
const census={};for(const u of B)census[CT[u]]=(census[CT[u]]??0)+1;
if(planes!==410||JSON.stringify(census)!=='{"51":10,"53":10,"57":10,"60":10,"62":10,"68":10,"69":10,"75":10,"79":10}')throw Error("incidence");
console.log(census);

```
