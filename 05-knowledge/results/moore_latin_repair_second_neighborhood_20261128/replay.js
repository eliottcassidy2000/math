"use strict";
const assert=require("node:assert/strict");

function scan(d,stars,strong=true){
 let bestT=Infinity,bestE=Infinity,tW,eW;
 const max=d-2-stars;
 const ceil=(a,b)=>Math.floor((a+b-1)/b);
 const better=(x,y)=>x[0]*y[1]>y[0]*x[1];
 for(let k=2;k<=max;k++){
  const m=d-k;
  for(let t=Math.max(1+2*k,1+m*m,1+k*m);t<=d*d+1;t++){
   const L=Math.max(2,d-Math.floor((t-1)/m)),P=Math.max(k*L,k*d-t+1);
   if(L>k||P>k*k)continue;
   const F=Math.max(k,m)+Math.max(P,k*m); if(strong&&65*(m*(t-k-1)+F)>t*(455+t))continue; const q=Math.floor(F/t),r=F-q*t;
   if((t-r)*q*(q-1)+r*q*(q+1)>k*(k+1))continue;
   const nn=t-1-Math.max(k,m), Q=Math.max(P,k*m)-k, mn=Math.floor(Q/nn), rr=Q-mn*nn;
   if(strong&&(nn-rr)*mn*(mn-1)+rr*mn*(mn+1)>k*(k-1))continue;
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
   function feasible(E){
    if(!strong||!B||B<=2||!better(M,M3))return true;
    const bot=2*(M[0]*M3[1]-M3[0]*M[1]);
    const need=Math.max(0,ceil((t*M3[1]-E*M3[0])*M[1],bot));
    for(let h=0;h<=t;h++){
     const lo=Math.max(need,3*t+(B-3)*h-2*E);
     const hi=Math.min(t-h,h*(h-1)/2,Math.floor(k*h/2),Math.floor(E/2));
     if(lo<=hi)return true;
    }
    return false;
   }
   let lo=initial,hi=Math.min(bestE,t*k);
   if(!feasible(hi))continue;
   while(lo<hi){const mid=Math.floor((lo+hi)/2);if(feasible(mid))hi=mid;else lo=mid+1;}
   if(lo<bestE){bestE=lo;eW=[k,t,M,B,M3,initial];}
  }
 }
 return {bestT,bestE,tW,eW};
}

const base=scan(57,1,false);
assert.deepEqual([base.bestT,base.bestE],[734,1589]);
for(let stars=0;stars<=3;stars++){
 const v=scan(57,stars);
 assert.deepEqual([v.bestT,v.bestE],[765,1590]);
 console.log(stars,v);
}
