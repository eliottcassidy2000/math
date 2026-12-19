# Forgetting reflection saves no four-row singleton observation cells

The exact [named-diagram panel](https://github.com/eliottcassidy2000/math/blob/62f9a0214111aa93381f27477da761eb707f0ab4/research/euler-elementary-singleton-census-exact-read-budgets.md) takes fifteen fixed cells or eight adaptive cells. For the **89 reflected classes**, instead of all 143 named diagrams, these budgets stay exactly the same in the first four updates. This is the cell-observation counterpart to [the unchanged local truth-table audit](https://github.com/eliottcassidy2000/math/blob/69ce28dcee43030dce9214776511d505511683e2/research/cauchy-elementary-singleton-optimal-truth-table-audit.md), with different queries and a separate finite lower bound.

For fixed banks the explanation is especially strong: all **37 inclusion-minimal difference masks survive**, not just enough of them for the same minimum. Drop reflected pairs from the constraints, compress constant and duplicate/up-to-complement columns, and the remaining minimal list is identical. Therefore every fixed bank valid for the quotient actually distinguishes the named diagrams as well (in this observation window). The 36 optimal banks counted below use representative columns after compression, not separate copies of repeated exterior cells.

For adaptive cells, 89 classes permit seven bits by cardinality alone, so the named eight-bit lower bound does not transfer. Instead, search all coordinate splits on the surviving *named rows*, stopping only when their reflected labels agree. A reflected pair may legitimately split between branches; replacing each pair by one representative before the search would not certify a physical observation strategy. Every first coordinate has a branch failing the six-further-read test. Depth eight succeeds.

## Standalone exact certificate

```js
const R=[],seen=new Set;
for(let r=0;r<256;r++){
 let a=Array(19).fill(0),b=0,s="";a[9]=1;
 for(let t=1;t<=4;t++){a=a.map((v,i)=>r>>(((a[i-1]??b)<<2)|(v<<1)|(a[i+1]??b))&1);b=r>>(7*b)&1;s+=a.slice(5,14).join("");}
 if(!seen.has(s)){seen.add(s);R.push(s);}
}
const rev=s=>[0,9,18,27].map(i=>s.slice(i,i+9).split("").reverse().join("")).join("");
const lbl=R.map(s=>s<rev(s)?s:rev(s)), where=[], cols=[], U=(1n<<BigInt(R.length))-1n;
for(let p=0;p<36;p++){const c=R.reduce((z,s,i)=>z|BigInt(+s[p])<<BigInt(i),0n);
 if(c!==0n&&c!==U&&!cols.includes(c)&&!cols.includes(c^U)){cols.push(c);where.push(p);}}
const W=R.map(s=>where.reduce((z,p,i)=>z|(+s[p]<<i),0)),pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const raw=new Set;
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)if(lbl[i]!==lbl[j])raw.add(W[i]^W[j]);
const M=[];for(const x of [...raw].sort((a,b)=>pop(a)-pop(b)))if(!M.some(y=>(x&y)===y))M.push(x);
const solutions=new Set;
function fit(mask,b){
 const y=M.find(x=>!(x&mask));
 if(y===undefined){solutions.add(mask);return;}
 if(!b)return;
 for(let j=0;j<where.length;j++)if(y>>j&1)fit(mask|(1<<j),b-1);
}
let k=0;for(;!solutions.size;k++)fit(0,k);
const bank=[...solutions][0];
const C=new Map;
function split(S,d){
 const nc=new Set(S.map(i=>lbl[i])).size;
 if(nc===1)return true;if(nc>2**d||!d)return false;
 const key=d+"/"+S.join(); if(C.has(key))return C.get(key);
 const cand=[];
 for(let j=0;j<where.length;j++){const a=[],b=[];
 for(const i of S)(W[i]>>j&1?a:b).push(i);
 if(a.length&&b.length&&Math.max(new Set(a.map(i=>lbl[i])).size,new Set(b.map(i=>lbl[i])).size)<=2**(d-1))cand.push([a,b]);}
 cand.sort((x,y)=>Math.abs(x[0].length-x[1].length)-Math.abs(y[0].length-y[1].length));
 const ok=cand.some(([a,b])=>split(a,d-1)&&split(b,d-1));C.set(key,ok);return ok;
}
let h=0;while(!split(R.map((_,i)=>i),h))h++;

const all=new Set;
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)all.add(W[i]^W[j]);
const full=[];for(const x of [...all].sort((a,b)=>pop(a)-pop(b)))if(!full.some(y=>(x&y)===y))full.push(x);
if(R.length!==143||new Set(lbl).size!==89||where.length!==24||M.length!==37||
 full.length!==M.length||!full.every(x=>M.includes(x))||M.filter(x=>pop(x)===1).length!==8||
 k-1!==15||h!==8||solutions.size!==36)throw Error("quotient budget");

```

Time-zero cells and constant columns are uninformative. At time t=4 the exterior background equals the time-two background for any binary uniform update starting from zero (the background map is fixed zero, quickly fixed one, or alternating), so it supplies no new column if not explicitly in the array. Complementary columns give equivalent one-bit tests after swapping their labels. The fixed hitting-set recursion branches on an unmet minimal constraint; the adaptive recursion branches on every usable coordinate, pruning only by distinct output labels versus remaining leaves. Neither optimization permits changing the public singleton input or reading a later cell.
