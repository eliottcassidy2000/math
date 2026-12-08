
"use strict";
const mod=(a,m)=>((a%m)+m)%m;
const eq=(a,b)=>{if(a!==b)throw Error(String(a)+" != "+String(b));};
const f=x=>(x**3n-x)/6n;
function kj(d){
 eq(d.reduce((s,x)=>s+x,0n),0n);
 let K=d.reduce((s,x)=>s+x*x,0n)/2n,J=d.reduce((s,x)=>s+x*x*x,0n)/6n;
 if(10n*J*J>K**3n)throw Error("cubic frontier");
 return [K,J];
}
function reg(t,u,v){return [t+u,t-u,-t+v,-t-v,0n];}
function salt(e,r){return [e+3n*r,e,e,e,-4n*e-3n*r];}
function value(C,d){const [K,J]=kj(d);const R=C*K+J;eq(R,d.reduce((s,x)=>s+f(C+x),0n)-5n*f(C));return R;}
for(let C=1n;C<=9n;C++)for(let i=-4n;i<=4n;i++)for(let u=0n;u<=3n;u++)for(let v=0n;v<=3n;v++){
 const d=reg(i,u,v),[K,J]=kj(d);eq(K,2n*i*i+u*u+v*v);eq(J,i*(u*u-v*v));
 const R=value(C,d);if(C%3n&&R%3n===0n)eq(R%9n,0n);
}
for(let C=1n;C<=15n;C++)if(C%3n){
 const e=C%3n===1n?1n:-1n;
 for(const M of [3n,9n,27n,81n,243n]){
  const map=new Set();for(let t=0n;t<M/3n;t++)map.add(mod(value(C,salt(e,t)),M));
  eq(map.size,Number(M/3n));for(const x of map)eq(x%3n,0n);
 }
}
for(const p of [5n,7n,11n,13n])for(let C=0n;C<p;C++){
 for(let n=0n;n<p;n++){
  let simple=false;
  for(let t=0n;t<p&&!simple;t++)for(let u=0n;u<p&&!simple;u++)for(let v=0n;v<p&&!simple;v++){
   if(mod(2n*C*t*t+(C+t)*u*u+(C-t)*v*v,p)!==n)continue;
   simple=!!(mod(2n*(C+t)*u,p)||mod(2n*(C-t)*v,p)||mod(4n*C*t+u*u-v*v,p));
  }
  if(!simple)throw Error("no simple root");
 }
}
for(let t=-7n;t<=7n;t++){const [K,J]=kj([t,t,t,t,-4n*t]);eq(10n*J*J,K**3n);}
console.log("PASS: coupled coordinates, the mod-9 failure, unit-prime lifting and sharp cubic frontier");
