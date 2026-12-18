"use strict";
const ps=[];for(let p=3;p<=61;p+=2)if(!ps.some(q=>p%q===0))ps.push(p);
const mod=(x,p)=>(x%p+p)%p;
let good=0,bad=0;
for(const p of ps){
 const B=Array.from({length:p},()=>Array(p).fill(0));B[0][0]=1;
 for(let i=1;i<p;i++)for(let j=0;j<=i;j++)B[i][j]=(B[i-1][j]+(j?B[i-1][j-1]:0))%p;
 function bin(n,k){let v=1;while(n||k){v=v*B[n%p][k%p]%p;n=Math.floor(n/p);k=Math.floor(k/p);}return v;}
 for(let k=2;k<=50;k++){
  let P=1;while(P*p<=k)P*=p;
  const a=Math.floor(k/P),t=k%P, N=P*p;
  if(a===1){
   for(let seed=2;seed<5;seed++){
    const C=Array.from({length:k+1},(_,j)=>j===k?2:mod(seed*j*j+j,p));
    const im=new Set(Array.from({length:N},(_,i)=>mod(C.reduce((s,x,j)=>s+x*bin(i,j),0),p)));
    if(im.size!==p)throw Error("missing obstruction "+[p,k,seed]);}
   bad++;continue;
  }
  let F=1;for(let j=1;j<=a;j++)F=F*j%p;let inv=1;while(inv*F%p!==1)inv++;
  const T=Array(N).fill(0);
  for(let x=0;x<P;x++){
   const t0=2*inv*bin(x,t)%p;
   const val=Array.from({length:p},(_,y)=>{let z=1;for(let j=0;j<a;j++)z=z*y%p;return mod(t0*(z-y),p);});
   const miss=Array.from({length:p},(_,j)=>j).find(j=>!val.includes(j));
   if(miss===undefined)throw Error("missing value");
   for(let y=0;y<p;y++)T[x+P*y]=mod(val[y]-miss,p);
  }
  const off=T[0],U=T.map(x=>mod(x-off,p));let V=U.slice(0,k+1),C=[];
  while(V.length){C.push(V[0]);V=V.slice(1).map((x,i)=>mod(x-V[i],p));}
  if(mod(C[k]-2,p)||new Set(U).size===p||U.some((u,i)=>mod(C.reduce((s,x,j)=>s+x*bin(i,j),0),p)!==u))throw Error("Newton test "+[p,k]);
  good++;
 }
}
const Q=ps.reduce((s,p)=>s*BigInt(p),1n),A=Q,B=(Q-1n)/2n;
const g=Array.from({length:80},(_,i)=>[A,A+B,A+2n*B+1n,A+B+1n][i%4]),T=[0n];for(const x of g)T.push(T.at(-1)+2n*x);
const D=x=>x.slice(1).map((a,i)=>a>x[i]?a-x[i]:x[i]-a);
if(D(D(g)).some(x=>x!==1n)||ps.some(p=>new Set(T.map(x=>x%BigInt(p))).size>2))throw Error("four-phase test");
console.log({good,bad,depthTwoLength:D(D(g)).length});
