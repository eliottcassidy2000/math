'use strict';
const mod=(x,q)=>(x%q+q)%q;
const gcd=(a,b)=>b===0?Math.abs(a):gcd(b,a%b);
const F=(u,a,b,w)=>u*a*a-(u+w)*b*b-w*(u*(u+w)-(w-2)**2);
let strips=0,moduli=0,rootChecks=0;
for(let u=24;u<=48;u++)for(let w=-8;w<=8;w++)
 for(let a=0;a<=9;a++)for(let b=0;b<=9;b++){
 if((u-a)%2||(u+w-b)%2)continue;
 const t=[(u+a)/2,(u-a)/2,(-u-w+b)/2,(-u-w-b)/2,w-1];
 const A=t.reduce((s,x)=>s+x*x,0),f=F(u,a,b,w),H=2*u+w;
 for(let J=-9;J<=9;J++){
  if(!J||f%(4*J))continue;
  const m=f/(4*J),d=(A+J-m)/2,j=4*J+w,q=Math.abs(J);
  if(m<=0||!Number.isInteger(d)||!j)continue;
  const lhs=2*(H-j)*a*a-2*(H+j)*b*b;
  const rhs=j*H*H+j*(w*w+4*(w-1)**2)-w*(2*w*w+4*(w-1)**2+4*(w-2)**2)+16*J*J-32*J*d;
  if(lhs!==rhs)throw Error("thin strip");
  strips++;
  if(mod(u*a*a-(u+j)*b*b-j*(u*(u+j)-(j-2)**2),q))throw Error("wrong conic");
  moduli++;
 }
}
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41])
 for(let j=1;j<p;j++){
  let n=0;for(let u=0;u<p;u++)if(!mod(u*(u+j)*(u*(u+j)-(j-2)**2),p))n++;
  if(n>4)throw Error("root count");
  rootChecks++;
 }
console.log({strips,moduli,rootChecks});
