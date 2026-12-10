"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
function binom(n,k){let s=1;for(let i=1;i<=k;i++)s=s*(n-i+1)/i;return Math.round(s);}
function conv(A,B){
 const r=Array(A.length+B.length-1).fill(0);
 A.forEach((a,i)=>B.forEach((b,j)=>r[i+j]+=a*b));return r;
}
let masks=0,lags=0;
for(const [p,e] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,1]]){
 const q=p**e,h=q/p,counts=Array.from({length:q},()=>Array(h+1).fill(0));
 for(let j=0;j<p**h;j++){
  let u=j;const flag=new Uint8Array(q),S=[];
  for(let r=0;r<h;r++){const b=r+h*(u%p);flag[b]=1;S.push(b);u=Math.floor(u/p);}
  for(let t=0;t<q;t++){
   let a=0;for(const x of S)a+=flag[(x+t)%q];
   counts[t][h-a]++;lags++;
  }masks++;
 }
 for(let t=1;t<q;t++){
  const d=gcd(t,h),ell=h/d,Z=Array.from({length:ell+1},(_,k)=>binom(ell,k)*((p-1)**k-(-1)**k));
  let M=[1];for(let i=0;i<d;i++)M=conv(M,Z);
  assert(M.every((v,i)=>v===counts[t][i]),"all lag mismatch coefficients");
 }
}
function example(f){
 const q=[9,5,7,11],m=q.reduce((x,y)=>x*y,1),o=[0,2,3,1],b=[1,2,1,1],w=[2,1,1,2],B=6;
 const base=[0,2,3,4],ph=[0,1,1,0];
 function H(i,k){const x=o[i],r=k%q[x];return B*k+base[i]+w[i]*(Number(x===0?f[r%3]===Math.floor(r/3):r===0)^ph[i]);}
 let s="";for(let k=0;k<m;k++)for(let i=0;i<4;i++){
  const j=(i+1)%4,d=H(j,k+Number(j===0))-H(i,k);
  assert(d>=0,"monotone");s+="U".repeat(b[i])+"V".repeat(d);
 }
 const start=s.indexOf("VU")+1,t=s.slice(start)+s.slice(0,start);
 const hist=x=>{const u={};for(const a of x){u[a.length]=(u[a.length]??0)+1;}return JSON.stringify(u);};
 return [hist(t.match(/U+/g)),hist(t.match(/V+/g))];
}
assert(JSON.stringify(example([0,0,0]))===JSON.stringify(example([0,2,0])),"actual run histograms insensitive");
console.log(JSON.stringify({masks,lags,runHistograms:example([0,0,0])}));

let generalMasks=0,generalLags=0;
const C=(n,k)=>k<0||k>n?0:binom(n,k);
for(const [p,e,l] of [[5,1,2],[5,2,2],[7,1,2],[7,1,3]]){
 const q=p**e,h=q/p,subs=[];
 for(let b=0;b<(1<<p);b++){
  const S=[];for(let j=0;j<p;j++)if((b>>>j)&1)S.push(j);
  if(S.length===l)subs.push(S);
 }
 const observed=Array.from({length:q},()=>Array(h*l+1).fill(0));
 for(let m=0;m<subs.length**h;m++){
  let t=m;const a=new Uint8Array(q),S=[];
  for(let i=0;i<h;i++){
   for(const j of subs[t%subs.length]){const x=i+h*j;S.push(x);a[x]=1;}
   t=Math.floor(t/subs.length);
  }
  for(let j=1;j<q;j++){
   let hits=0;for(const x of S)hits+=a[(x+j)%q];
   observed[j][h*l-hits]++;generalLags++;
  }generalMasks++;
 }
 const L0=Array.from({length:l+1},(_,k)=>C(l,k)*C(p-l,k));
 const L1=Array.from({length:l+1},(_,k)=>C(l-1,k)*C(p-l,k)-C(l,k)*C(p-l-1,k-1));
 for(let d=1;d<=h;d++)if(h%d===0){
  let A=[1],B=[1];for(let i=0;i<h/d;i++){A=conv(A,L0);B=conv(B,L1);}
  const Z=A.map((a,i)=>a-B[i]);let P=[1];for(let i=0;i<d;i++)P=conv(P,Z);
  for(let j=1;j<q;j++)if(gcd(j,h)===d)assert(P.every((v,k)=>v===observed[j][k]),"Johnson transfer count");
 }
}
console.log(JSON.stringify({generalMasks,generalLags}));
