"use strict";
// Node.js, no dependencies. Run with one or more widths in 50..54; default 53.
// solveBand adapted from Nemenyi's exact width-50 arithmetic chart.
// Larger widths need up to two simultaneous arrays of size 2^25.
function oddComposite(x){if(x<9||x%2===0)return false;for(let p=3;p*p<=x;p+=2)if(x%p===0)return true;return false;}
function A203069(n){const S=new Set([1]),p=[1];let k=1;const clip=[0];while(clip.length<n){let x=1;while(S.has(x)||!oddComposite(k+x))x++;S.add(x);p.push(x);k=x;if(x<=n)clip.push(x-1);}return clip;}
function solveBand(P,w){
const piv=new Map(),n=P.length,all=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const g=P[i]^P[j];let row=(BigInt(g)<<BigInt(7*i))^(BigInt(g)<<BigInt(7*j));all.push([row,i,j]);if(j-i<=w)continue;
 let b=1;
 while(row){const p=row&-row;if(!piv.has(p)){piv.set(p,[row,b]);break;}const[o,z]=piv.get(p);row^=o;b^=z;}
 if(!row&&b)return null;
}
const words=[0n],free=[];for(let j=0;j<7*n;j++){const p=1n<<BigInt(j);if(!piv.has(p))free.push(p);}
function parity(x){let p=0;while(x){p^=1;x&=x-1n;}return p;}
const pivs=Array.from(piv).sort((a,b)=>a[0]>b[0]?-1:1);
function lift(w,c){for(const[k,[r,b]]of pivs)if((c*b)^parity(w&r))w|=k;return w;}
const one=lift(0n,1);const bits=x=>all.reduce((s,[v],i)=>s|(BigInt(parity(x&v))<<BigInt(i)),0n);
const nPiv=new Map();
for(const f of free){let v=bits(lift(f,0));while(v){const q=v&-v;if(!nPiv.has(q)){nPiv.set(q,v);break;}v^=nPiv.get(q);}}
return {rank:piv.size,maskDim:nPiv.size,error:bits(one)^((1n<<BigInt(all.length))-1n),basis:[...nPiv.values()],all};}
function spectrum(S){
 const T=Array(254).fill(0),pop=w=>{w-=(w>>>1)&0x55555555;w=(w&0x33333333)+((w>>>2)&0x33333333);return ((((w+(w>>>4))&0x0f0f0f0f)*0x01010101)>>>24);};
 function lanes(x){return Int32Array.from(T,(_,j)=>Number((x>>BigInt(32*j))&0xffffffffn));}
 const v=lanes(S.error),B=S.basis.map(lanes);
 let hw=0;for(const i of v)hw+=pop(i);
 let best=hw,count=1;
 for(let it=1;it<(1<<B.length);it++){
  const row=B[31-Math.clz32(it&-it)];
  for(let j=0;j<row.length;j++)if(row[j]){hw-=pop(v[j]);v[j]^=row[j];hw+=pop(v[j]);}
  if(hw<best){best=hw;count=1;}else if(hw===best)count++;
 }return [best,count];
}


function compact(S){
 const n=S.all.length,d=S.basis.length,ans=new Map();let fixed=0,offset=0;
 let xs=[S.error,...S.basis];
 for(let j=0;j<n;j++){
  let m=0;for(let a=1;a<xs.length;a++)if(xs[a]&1n)m+=2**(a-1);
  const sig=xs[0]&1n?-1:1;
  if(!m)fixed+=(sig===-1);else ans.set(m,(ans.get(m)??0)+sig); 
  offset+=(sig===-1);for(let a=0;a<xs.length;a++)xs[a]>>=1n;
 }
 const signed=[...ans].filter(([m,c])=>c);
 return {offset,fixed,signed,dim:d};
}

const eliminationOrder=function eliminateGraph(dim,signed){
const sets=signed.map(([m])=>BigInt(m)),ord=[];for(let j=0;j<dim;j++){const test=[];let used=ord.reduce((a,[x])=>a|1n<<BigInt(x),0n);for(let i=0;i<dim;i++)if(!((used>>BigInt(i))&1n)){
 const bit=1n<<BigInt(i),b=sets.reduce((a,s)=>(s&bit)?a|s:a,0n);test.push([i,b,b.toString(2).replace(/0/g,"").length]);}
 test.sort((a,b)=>a[2]-b[2]);const [i,b,w]=test[0],bit=1n<<BigInt(i);ord.push([i,w]);for(let x=sets.length-1;x>=0;x--)if(sets[x]&bit)sets.splice(x,1);if(b^bit)sets.push(b^bit);
}
return ord;};
const optimize=undefined;
const P=A203069(128);
for(const w of (process.argv.length>2?process.argv.slice(2).map(Number):[53])){
 if(!Number.isInteger(w)||w<50||w>54)throw Error("use widths 50..54");
 const c=compact(solveBand(P,w));
 if(c.dim>53||c.signed.reduce((a,[,v])=>a+Math.abs(v),0)>=32768)throw Error("integer range");
 const order=eliminationOrder(c.dim,c.signed), r=optimize(c,order);
 if(w<=53&&r.best!==960)throw Error("minimum disagrees at "+w);
 console.log({w,dimension:c.dim,terms:c.signed.length,maxScope:Math.max(...order.map(v=>v[1])),optimum:r.best,maxSignSum:r.constant});
}
