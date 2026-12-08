"use strict";
const ck=(b,m)=>{if(!b)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i);
const loss=(x,k)=>x>=1?1:-Math.expm1(k*Math.log1p(-x));
function coeff(K){
 let a=[0,.5];for(let k=1;k<K;k++)a.push(a[k]*(2*k-1)/(2*k+2));return a;
}
const K=4096,a=coeff(K),tail=1-a.reduce((x,y)=>x+y,0),checks=[];
for(const d of [0,.0001,.002,.02,.05,.15,.3,.7,1]){
 const x=d*d,s=1-x,v=a.reduce((w,c,k)=>w+(k?c*loss(x,k):0),0);
 ck(v<=d+1e-12&&d-v<=tail+1e-12,"Catalan truncation");
 const t=R(30).reduce((w,j)=>w+2**(-j/2)*loss(x,2**j),0);
 ck(!d||t/d<9&&t/d>.9,"dyadic equivalence");
 checks.push([d,v,t]);
}
const q=18480,phi=3840,P=9239;
function L(n){for(let a=2;a*a<=n;a++)if(n%a===0){let b=n;while(b%a===0)b/=a;return b===1?Math.log(a):0;}return Math.log(n);}
function leg(n){let x=n%P,k=(P-1)/2,y=1;if(!x)return 0;for(;k;k>>=1,x=x*x%P)if(k&1)y=y*x%P;return y===1?1:-1;}
const Z=2**20,rec=[];for(let n=q+1;n<2*Z;n+=q){const w=L(n)*(1-leg(n));if(w)rec.push([n,w]);}
const deg=[1,16,256,4096,65536,Z],bands=deg.map(()=>0);
let S=0,t0=0,D=0;
for(const [b,amt] of [...rec,[2*Z,0]]){
 const lo=Math.max(Z,t0,phi*S),hi=b;
 if(hi>lo){
  D+=((hi-phi*S)**2-(lo-phi*S)**2)/(2*phi);
  const dt=(hi-lo)/256;
  for(let i=0;i<256;i++){
   const t=lo+(i+.5)*dt,v=t/phi,w=v+S,x=((v-S)/w)**2;
   deg.forEach((k,j)=>bands[j]+=dt*w*loss(x,k));
  }
 }
 t0=b;S+=amt;
}
ck(bands.every((x,i)=>x<=Math.sqrt(deg[i])*D+1e-6),"individual tensor bound");
console.log({K,tail,checks,arithmetic:{q,P,Z,areaOverZ32:D/Z**1.5,normalizedTensorLoss:bands.map((x,i)=>[deg[i],x/(Math.sqrt(deg[i])*Z**1.5)])}});
