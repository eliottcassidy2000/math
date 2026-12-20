# Complete Gold32 frontier when all planes share a minimum-score form

The [unrestricted union census within the 410 optimal planes](https://github.com/eliottcassidy2000/math/blob/b687cf0e48b5d496f45b57e94b6127a52a8f2c0a/research/elliptic-gold32-waiver-28-31-shared-form.md) found that every maximizer through budget 31 shares a minimum-score form. For the restricted question where that shared form is required, one can finish the entire frontier by examining subsets of its incident planes. A form of score −12 has degree 7, 8, 9, 12, 14, or 18 in this graph, with multiplicities 10, 10, 10, 10, 20, 10 respectively. Those degrees bound the enumeration and imply that no centered family has more than 18 planes.

    family size     minimum waiver size
     1– 6           14,18,23,23,27,27
     7–12           30,30,31,33,34,34
    13–18           36,36,38,38,39,39

So for centered families the successive maximum sizes from budget 27 upward are 6,8,9,10,12,14,16,18 (with plateaus), and the whole 18-plane star fits in just 39 named waivers. At size 18 there are ten such stars. Counts in the replay refer to (chosen common form, family) pairs; only singletons can be counted twice because two distinct planes intersect in at most one nonzero form.

This does **not** assert that unrestricted maximizing families at budgets >=32 share a form. In fact at size 3 the unrestricted optimum needs 22 rather than 23, so centered structure is not an automatic property of every union minimum.

```js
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


const K=Array.from({length:19},()=>[100,0]),hist={};
for(const f of L){
 const A=E.map((t,i)=>t.includes(f)?i:-1).filter(i=>i>=0);
 hist[A.length]=(hist[A.length]??0)+1;
 function go(j,k,V){
  if(k){const d=pop(V);if(d<K[k][0])K[k]=[d,0];if(d===K[k][0])K[k][1]++;}
  for(let i=j;i<A.length;i++)go(i+1,k+1,V|badset[A[i]]);
 }
 go(0,0,0n);
}
return {hist,K:K.slice(1)};})();
if(JSON.stringify(cap)!=="{\"hist\":{\"7\":10,\"8\":10,\"9\":10,\"12\":10,\"14\":20,\"18\":10},\"K\":[[14,820],[18,120],[23,110],[23,20],[27,240],[27,40],[30,160],[30,20],[31,20],[33,10],[34,160],[34,10],[36,290],[36,20],[38,480],[38,30],[39,180],[39,10]]}")throw Error("centered frontier");
console.log(cap);
```
