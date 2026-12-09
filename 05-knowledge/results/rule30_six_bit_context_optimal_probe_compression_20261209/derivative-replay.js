"use strict";
const ok=(x,s)=>{if(!x)throw Error(s)};
const pc=n=>{let t=0;for(;n;n&=n-1n)t++;return t;};
function F(x){let a=[0,...Array.from({length:6},(_,j)=>x>>j&1)];while(a.length>1)a=a.slice(1,-1).map((b,i)=>a[i]^(b|a[i+2]));return a[0];}
const T=Array.from({length:64},(_,x)=>F(x));
function D(s,x){let a=0;for(let b=s;;b=(b-1)&s){a^=T[x^b];if(!b)return a;}}
function classes(Q){const M=new Map;for(let x=0;x<64;x++){const k=Q.map(s=>D(s,x)).join("");if(!M.has(k))M.set(k,[]);M.get(k).push(x);}return [...M.values()];}
const low=Array.from({length:64},(_,x)=>x).filter(s=>pc(BigInt(s))<=2);
const cls=classes(low);
ok(cls.length===60&&JSON.stringify(cls.filter(a=>a.length>1))==="[[21,37,53],[25,41,57]]","two triples");
const panel=[1,2,5,9,21,37];
for(let x=0;x<64;x++){const [u,v,w,z,q,r]=panel.map(s=>D(s,x));const e=1^r,f=1^q,R=e|f,c=z^1^R,d=w^1^R,b=u^(w&z),a=v^1^c^(c&d&R);
 ok((a+2*b+4*c+8*d+16*e+32*f)===x,"formula");}
const base=[0,1,2,4,8,16,32];ok(Math.max(...classes(base).map(a=>a.length))===7&&classes([...base,21,37,49]).length===64,"baseline exact");
const ALL=(1n<<64n)-1n, P=new Map;
for(let s=0;s<64;s++){
 const degree=pc(BigInt(s));if(degree>3)continue;
 let k=0n;for(let x=0;x<64;x++)if(D(s,x))k|=1n<<BigInt(x);
 if(k&1n)k^=ALL;
 if(k&&!P.has(k))P.set(k,{s,k,degree});
}
const S=[...P.values()].filter(p=>pc(p.k)===32);
let good=0,minThird=6;
function panels(start,n,Q){
 if(n===0){if(classes(Q.map(x=>x.s)).length===64){
  good++;minThird=Math.min(minThird,Q.filter(v=>v.degree===3).length);
  ok(Q.some(x=>x.s===21)&&Q.some(x=>x.s===37),"forced cubic classes");
 }return;}
 for(let i=start;i<=S.length-n;i++)panels(i+1,n-1,[...Q,S[i]]);
}
panels(0,6,[]);ok(good===21&&minThird===2,"optimal fixed panels");
const memo=new Map();
function opt(S,n){
 if(n===1)return {c:0,m:0};
 if(memo.has(S))return memo.get(S);
 let best=null;
 for(const p of P.values()){
  let B=S&p.k;if(pc(B)!==n/2)continue;
  const L=opt(S^B,n/2),R=opt(B,n/2);if(!L||!R)continue;
  const k=+(p.degree===3),c=L.c+R.c+k*n,m=Math.max(L.m,R.m)+k;
  if(!best||c<best.c||c===best.c&&m<best.m)best={c,m,k,s:p.s,L,R};
 }
 memo.set(S,best);return best;
}
const tree=opt(ALL,64),hist=[0,0,0,0];
function census(v,n=0){if(v.s===undefined)hist[n]++;else{census(v.L,n+v.k);census(v.R,n+v.k);}}census(tree);
ok(tree.c===12&&tree.m===2&&hist.join()==="56,4,4,0","optimal adaptive cubic cost");
console.log({panel, optimalFixedPanels:good, adaptiveCubicCost:tree.c, hist});
