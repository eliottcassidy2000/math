"use strict";

function calc(R){let n=R.length,N=1<<n,d=new Int32Array(N*n);
for(let i=0;i<n;i++) d[(1<<i)*n+i]=1;
for(let m=1;m<N-1;m++)for(let o=m;o;o&=o-1){const i=31-Math.clz32(o&-o),v=d[m*n+i];if(!v)continue;for(let b=R[i]&~m;b;b&=b-1){let z=b&-b;d[(m|z)*n+31-Math.clz32(z)]+=v;}}
return d.slice((N-1)*n).reduce((s,j)=>s+j,0);}
function rows(w){let n=(1+Math.sqrt(1+8*w.length))/2,R=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(w[k++]==="1")R[i]|=1<<j;else R[j]|=1<<i;return R}
function flip(r,i,j){r[i]^=1<<j;r[j]^=1<<i;}
function c3(r){let b=0;for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++)for(let k=j+1;k<r.length;k++)if(!!(r[i]&1<<j)===!!(r[j]&1<<k)&&!!(r[j]&1<<k)===!!(r[k]&1<<i))b++;return b}
function one(r,h){let out=[];const c=c3(r);for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){flip(r,i,j);let H=calc(r);if(H===h)out.push([i,j,c3(r)-c]);flip(r,i,j)}return out}

function make7(tag){let d=[18,12,17,5,10];const bits=(8064).toString(2).split("").reverse().map(x=>1-Number(x));const n=5+bits.length, mask=tag+bits.reduce((s,b,i)=>s+(b<<(i+5)),0), full=(1<<n)-1;
const R=d.map(x=>x|(full^31));for(let i=5;i<n;i++)R.push(full^((1<<(i+1))-1));
return R.map((x,i)=>x|((1-((mask>>i)&1))<<n)).concat(mask);}
const deg=R=>R.map(x=>x.toString(2).replaceAll("0","").length+1);

function host(r,t,U,core,extras){
 const n=r.length, R=r.map(BigInt), labels={};
 for(let i=1;i<=U;i++)if(i<=t||i>t+n){labels[i]=R.length;R.push(0n);}
 for(let i=1;i<=U;i++)if(labels[i]!==undefined){
   const v=labels[i];
   for(let j=1;j<i;j++)if(labels[j]!==undefined)R[v]|=1n<<BigInt(labels[j]);
   if(i>t+n)R[v]|=(1n<<BigInt(n))-1n;
   else for(let vj=0;vj<n;vj++)R[vj]|=1n<<BigInt(v);
 }
 return {R,E:core.concat(extras.map(([a,b])=>[labels[a],labels[b]])),labels};
}
const change=(R,i,j)=>{R[i]^=1n<<BigInt(j);R[j]^=1n<<BigInt(i)};
function scores(R,S){
 let Q=[],W=[];
 for(let i=0;i<R.length;i++)((S>>BigInt(i))&1n?Q:W).push(i);
 let V=((1n<<BigInt(R.length))-1n)^S;
 function rank(l,cut){
   let piv=new Map(),out=0;
   for(let i of l){let r=R[i]&cut;while(r){const b=r&-r;if(!piv.has(b)){piv.set(b,r);out++;break}r^=piv.get(b);}}
   return out;
 }
 return rank(Q,V)+rank(W,S)
}
function states(R,E){return Array.from({length:2**E.length},(_,s)=>{const T=R.slice();E.forEach(([i,j],k)=>{if(s&1<<k)change(T,i,j)});return T})}

const F=x=>x*(x*x-1)/6;
function reps(N,lo=2){const t=[0];while(F(t.length)<=N)t.push(F(t.length));const inv=new Map(t.slice(lo).map((v,i)=>[v,i+lo]));const ans=[];function go(n,k,l,a){if(k===1){const q=inv.get(n);if(q>=l)ans.push(a.concat(q));return}for(let i=l;i<t.length&&k*t[i]<=n;i++)go(n-t[i],k-1,i,a.concat(i));}go(N,5,lo,[]);return ans;}
const dist=(a,b)=>a.reduce((s,x,i)=>s+Math.abs(x-b[i]),0);
const m=a=>a.reduce((p,x)=>[p[0]+x,p[1]+x*x],[0,0]).join(",");

const assert=require("node:assert/strict");
const a=host([1210,1860,1489,550,394,1366,281,1642,137,373,856],4,51,[[2,7],[7,10]],[[21,22],[26,27],[32,33]]);
const b=host(make7(5),6,102,[[2,18],[3,18]],[[27,28],[35,36]]);
const moves = [
 [a,11,65537,49,[10,a.labels[22],a.labels[27],a.labels[32],a.labels[51]],[[10,22,27,32,51],[11,21,26,33,51]],[10740039680n,50331832n],[85,102]],
 [b,19,458759,62,[2,b.labels[27],b.labels[36],b.labels[62],b.labels[102]],[[22,27,36,62,102],[23,28,35,62,102]],[103481868295n,11n],[441,619]]
];
for(const [o,n,h,c,mark,ind,masks,reprCount] of moves){
 const all=states(o.R,o.E), base=(1n<<BigInt(n))-1n;
 const getInd=R=>R.map(z=>z.toString(2).replaceAll("0","").length+1);
 for(const [i,j] of [[0,0],[all.length-1,1]]){
   const R=all[i], core=R.slice(0,n).map(x=>Number(x&base));
   // The exterior rankings are transitive and cross-edges to the core are uniform.
   const actual=getInd(R);
   assert.deepEqual(mark.map(v=>actual[v]),ind[j]);
   assert.equal(ind[j].reduce((s,x)=>s+F(x),0),(h-1)/2+j);
   assert.equal(c3(core),c);
   assert.equal(calc(core),h+2*j);
   const rest=actual.slice(n);
   assert.equal(new Set(rest).size,rest.length);
   for(let v=n;v<R.length;v++)for(let w=n;w<R.length;w++)
      assert.equal(Boolean(R[v]>>BigInt(w)&1n),rest[v-n]>rest[w-n]);
 }
 const k=(h-1)/2, A=reps(k),B=reps(k+1);
 assert.deepEqual([A.length,B.length],reprCount);
 const K=new Set(A.map(m));
 assert.ok(B.every(b=>!K.has(m(b))));
 for(let x=1;F(x)+3*F(x+2)<=k;x++){
   for(let w=1;F(w)<=k;w++)assert.notEqual(F(x)+3*F(x+2)+F(w),k);
 }
 const readings=all.map(T=>masks.map(M=>scores(T,M)).join());
 assert.equal(readings.filter(x=>x===readings[0]).length,1);
 if(n===19){
  assert.equal(readings.filter(x=>x===readings.at(-1)).length,1);
  for(let j=0;j<16;j++){
   const bit=i=>(j>>i)&1;
   assert.equal(readings[j],[8+2*(bit(0)+bit(2)+bit(3)),4+2*bit(1)].join());
  }
 }
 console.log({h,order:o.R.length,flips:o.E,sourceRead:readings[0],targetRead:readings.at(-1)});
}
for(const [n,HC,cc] of [[7,175,14],[8,629,20],[9,3267,30]]){
 const m=n===8?9:n;
 const R=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>((j-i+m)%m)>0&&((j-i+m)%m)<=m/2).reduce((s,j)=>s+(1<<j),0));
 assert.equal(calc(R),HC);assert.equal(c3(R),cc);
}
const pal=Array.from({length:7},(_,i)=>[1,2,4].reduce((s,x)=>s+(1<<((x+i)%7)),0));assert.equal(calc(pal),189);assert.equal(c3(pal),14);
