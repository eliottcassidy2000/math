"use strict";
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const S=W.map(w=>{const a=[0];for(const g of w)a.push(a.at(-1)+1+Number(g));return a;});
const P=[3,5,7,11,13,17,19,23],M=P.reduce((a,b)=>a*b,1);
const A=S.map(s=>{let R=[0],m=1;for(const p of P){const bad=new Set(s.map(x=>(p-x%p)%p));R=R.flatMap(r=>Array.from({length:p},(_,i)=>r+i*m).filter(x=>!bad.has(x%p)));m*=p;}return R;});
const ban=new Uint8Array(Math.ceil(M/8));for(const p of P)for(let x=0;x<M;x+=p)ban[x>>>3]|=1<<(x&7);
function blocked(x){x%=M;return (ban[x>>>3]>>(x&7))&1;}
let en=M-1;while(blocked(en))en--;
const V=[],big=[];let prev=en-M,last=-1,first=-1;
function add(x){if(last>=0){if(x-last>19)big.push(last,x);if(x-prev>=19)V.push(prev,last,x);}prev=last>=0?last:prev;last=x;}
for(let x=0;x<M;x++)if(!blocked(x)){if(first<0)first=x;add(x);}add(M+first);
if(big.length!==24)throw Error("base wheel lacks the 12 length-20 barriers");
function i0(a,k,x){let L=0,R=a.length/k;while(L<R){let m=(L+R)>>1;if(a[m*k]<x)L=m+1;else R=m;}return L*k;}
function gaps(cap,pv){
 const G=[];
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)for(const x of A[i])for(let y of A[j]){
  let e=x+S[i].at(-1);while(y<=e)y+=M;
  if([0,1,2].some(k=>{let l=i0(big,2,e-k*M);return l<big.length&&big[l+1]+k*M<=y;}))continue;
  const F=pv.map(p=>new Uint8Array(p));
  for(const g of F){let p=g.length;for(let t of S[i])g[(x+t)%p]=1;for(let t of S[j])g[(y+t)%p]=1;}
  for(let k=0;k<=2;k++){let l=i0(V,3,e-k*M);while(l<V.length&&V[l+2]+k*M<=y){if(V[l+2]-V[l]>cap)for(let g of F)g[(V[l+1]+k*M)%g.length]=1;l+=3;}}
  const R=F.map(g=>Array.from({length:g.length},(_,h)=>h).filter(h=>!g[(g.length-h)%g.length]));
  if(R.every(g=>g.length))G.push({i,j,x,y,e,R});
 }return G;
}
function fill(e,y,phases){
 let old=e,h=0;for(let a=e+1;a<=y;a++)if(!blocked(a)&&phases.every(([p,r])=>(a+r)%p)){h=Math.max(h,a-old);old=a;}
 if(old!==y)throw Error("right endpoint");return h;
}
const u=gaps(18,[29]),v=gaps(19,[29,31]);
const pred=a=>a.map(({i,j,R})=>[i,j,R]);
if(JSON.stringify(pred(u))!==JSON.stringify([[2,9,[[5]]],[7,5,[[1]]]]))throw Error("29 capacity");
if(JSON.stringify(pred(v))!==JSON.stringify([[2,9,[[5],[6]]],[7,5,[[1],[22]]]]))throw Error("31 candidates");
for(const x of u)if(fill(x.e,x.y,[[29,x.R[0][0]]])!==18)throw Error("29 witness");
for(const x of v)if(fill(x.e,x.y,[[29,x.R[0][0]],[31,x.R[1][0]]])!==21)throw Error("31 obstruction");
const i=2,j=8,x=105795748,y=108115454,e=x+S[i].at(-1),r=24,t=6;
if(!A[i].includes(x)||!A[j].includes(y)||S[i].some(v=>(v+x+r)%29===0||(v+x+t)%31===0)||S[j].some(v=>(v+y+r)%29===0||(v+y+t)%31===0))throw Error("31 template witness phases");
if(fill(e,y,[[29,r],[31,t]])!==20)throw Error("31 cap-40 witness");
console.log({u,v,minBridgePhysical:40,witness:{i,j,x,y,r,t,k:808}});
