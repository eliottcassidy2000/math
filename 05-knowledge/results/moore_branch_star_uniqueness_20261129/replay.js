"use strict";
const assert=require("node:assert/strict");
function squares(n,c){const q=Math.floor(n/c),r=n%c;return c*q*q+r*(2*q+1);}
function scan(c){
 let bestT=Infinity,bestE=Infinity,tW,eW;
 const d=57,m0=56,f=d-c,max=c-1;
 const ceil=(a,b)=>Math.floor((a+b-1)/b);
 const better=(x,y)=>x[0]*y[1]>y[0]*x[1];
 for(let k=f+1;k<=max;k++){
  const m=d-k;
  for(let t=Math.max(1+2*k,1+m*m,1+k*m);t<=m0*c;t++){
   const L=Math.max(f+1,d-Math.floor((t-1)/m)),P=Math.max(k*L,k*d-t+1);
   if(L>k||P>k*k)continue;
   const F=Math.max(k,m)+Math.max(P,k*m); if(t-Math.ceil(t/c)<m*m)continue;
   if(56*(m*(t-k-1)+F)>392*t+t*t-8*squares(t,c))continue; const q=Math.floor(F/t),r=F-q*t;
   if((t-r)*q*(q-1)+r*q*(q+1)>k*(k+1))continue;
   const nn=t-1-Math.max(k,m), Q=Math.max(P,k*m)-k, mn=Math.floor(Q/nn), rr=Q-mn*nn;
   if((nn-rr)*mn*(mn-1)+rr*mn*(mn+1)>k*(k-1))continue;
   let M=[0,1],M3=[0,1],B;
   for(let a=L;a<=k;a++){
    const b=Math.max(a,d+(d-a-1)*m-(t-1));
    if(b>k)continue;
    const frac=[a+b,a*b];
    if(better(frac,M))M=frac;
    if(a===2)B=b;
    else if(better(frac,M3))M3=frac;
   }
   if(!M[0])continue;
   if(t<bestT){bestT=t;tW=[k,t];}
   const initial=Math.max(ceil(t*M[1],M[0]),ceil(k+P+L*(t-k-1),2));
   if(initial>=bestE)continue;
   if(initial<bestE){bestE=initial;eW=[k,t];}
  }
 }
 return {bestT,bestE,tW,eW};
}


const rows={};
for(let c=30;c<=55;c++)rows[c]=scan(c);
const min=key=>Math.min(...Object.values(rows).map(row=>row[key]));
assert.equal(min("bestT"),765);assert.equal(min("bestE"),1987);
assert.deepEqual([rows[30].bestT,rows[30].bestE],[1604,22457]);
for(const c of [55,54,50,40,35,31,30])console.log(c,rows[c]);
const ceil=(a,b)=>Math.floor((a+b-1)/b);
let T,E=Infinity,where=[];
for(let t=rows[30].bestT;t<=1680;t++){
 const x=Math.max(0,ceil(56*29*t-(392*t+t*t-8*squares(t,30)),56));
 for(let h=ceil(28*x,29);h+x<=t;h++){
  if(h*h-squares(h,30)<x*28*27)continue;
  const D=BigInt(x*(112*28-2*h));
  if(D>0n&&D*D>225n*BigInt(56*x-squares(x,30))*BigInt(56*h-squares(h,30)))continue;
  if(T===undefined)T=t;
  const e=ceil(28*t+h,2);
  if(e<E){E=e;where=[];}
  if(e===E)where.push([t,x,h]);
  break;
 }
}
assert.deepEqual([T,E,where],[1662,23520,[[1680,0,0]]]);
console.log({thirtyActiveBranches:{T,E,where}});
