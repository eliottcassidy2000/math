'use strict';
const assert=require('node:assert/strict');
const mod=(x,p)=>((x%p)+p)%p;
const F=x=>(x*x*x-x)/6n;
const signs=[[1n,1n,1n],[1n,-1n,-1n],[-1n,1n,-1n],[-1n,-1n,1n]];
const list=(u,v,w,A,y,sign)=>signs.map(([i,j,k])=>(A+i*u+j*v+sign*k*w)/2n).concat(y);
const powerSum=(a,k)=>a.reduce((s,x)=>s+x**k,0n);
const height=a=>a.reduce((s,x)=>s+F(x),0n);
function check(u,v,w,A,y){
 const a=list(u,v,w,A,y,-1n),b=list(u,v,w,A,y,1n);
 const h=u*v*w,D=3n*(u*u+v*v+w*w)-4n,H=height(a);
 assert(a.concat(b).every(x=>x>=2n));
 for(const k of [1n,2n])assert.equal(powerSum(a,k),powerSum(b,k));
 assert.equal(height(b),H+h);
 assert.equal(12n*H,A**3n+D*A-6n*h+2n*(y**3n-y));
 return H;
}
for(let u=1n;u<=9n;u++)for(let v=1n;v<=9n;v++)for(let w=1n;w<=9n;w++)
 for(let j=0n;j<4n;j++)check(u,v,w,u+v+w+4n+2n*j,2n+j);
for(const [u,v,w,A,y,expected] of [[7n,7n,1n,85n,12n,53514n],[1n,1n,1n,7n,2n,32n],[3n,3n,3n,13n,2n,254n]])
 assert.equal(check(u,v,w,A,y),expected);
assert.equal(53514%1573,32);
const isprime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
for(let p=5;p<=97;p++)if(isprime(p)){
 const f=(A,y,D)=>A*A*A+D*A+2*y*y*y-2*y;
 let minimum=Infinity;
 for(let D=0;D<p;D++){
  const n=Array(p).fill(0), witnesses=[];
  for(let A=0;A<p;A++)for(let y=0;y<p;y++){
   if(mod(3*A*A+D,p)===0&&mod(6*y*y-2,p)===0)continue;
   const c=mod(f(A,y,D),p);++n[c];witnesses[c]=[A,y];
  }
  for(let c=0;c<p;c++){
   assert(n[c]>0);
   let [A,y]=witnesses[c];
   const run=Array.from({length:p},(_,i)=>mod(3*A*A+D,p)?f(A+i*p,y,D):f(A,y+i*p,D));
   assert(run.some(q=>mod(q-c-p,p*p)===0));
  }
  minimum=Math.min(minimum,...n);
 }
 if(p<11)console.log('prime',p,'minimum regular pairs',minimum);
}
for(const p of [2n,3n])for(let e=1n;e<=6n;e++){
 const m=p**e,s=new Set;
 for(let y=0n;y<p*m;y++){if(p===2n&&y%2n)continue;s.add(F(y)%m);}
 assert.equal(s.size,Number(m));
}
console.log('Walsh lists, regular finite-field witnesses, and prime-power lifts passed.');
