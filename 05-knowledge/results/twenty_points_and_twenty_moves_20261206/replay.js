'use strict';
const assert=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i), m=x=>(x%3+3)%3;
function field(P){
 const d=P.length,q=3**d;
 const digits=x=>R(d).map(i=>Math.floor(x/3**i)%3);
 const enc=a=>a.reduce((v,x,i)=>v+m(x)*3**i,0);
 const add=(a,b)=>enc(digits(a).map((x,i)=>x+digits(b)[i]));
 const neg=a=>enc(digits(a).map(x=>-x));
 function mul(a,b){
  const A=digits(a),B=digits(b),z=Array(2*d-1).fill(0);
  A.forEach((x,i)=>B.forEach((y,j)=>z[i+j]+=x*y));
  for(let i=z.length-1;i>=d;i--)for(let j=0;j<d;j++)z[i-d+j]-=m(z[i])*P[j];
  return enc(z.slice(0,d));
 }
 function power(a,k){let z=1;while(k){if(k%2)z=mul(z,a);a=mul(a,a);k=Math.floor(k/2);}return z;}
 for(let a=1;a<q;a++)assert.equal(power(a,q-1),1);
 const sub=(a,b)=>add(a,neg(b)), div=(a,b)=>{assert(b);return mul(a,power(b,q-2));};
 function plus(A,B){
  if(!A)return B;if(!B)return A;
  const [x,y]=A,[z,w]=B;
  if(x===z&&y===neg(w))return null;
  const l=x===z?div(neg(x),y):div(sub(w,y),sub(z,x));
  const xx=sub(sub(add(mul(l,l),1),x),z);
  return [xx,sub(mul(l,sub(x,xx)),y)];
 }
 function scalar(a,k){let z=null;while(k){if(k%2)z=plus(z,a);a=plus(a,a);k=Math.floor(k/2);}return z;}
 const points=[null];
 for(const x of R(q))for(const y of R(q))if(mul(y,y)===add(sub(power(x,3),power(x,2)),1))points.push([x,y]);
 const frob=a=>a&&a.map(x=>power(x,3));
 return {points,scalar,plus,frob};
}
const cnt=(E,n)=>E.points.filter(a=>E.scalar(a,n)===null).length;
const F27=field([1,0,2]), F81=field([2,1,0,0]);
assert.deepEqual([F27.points.length,cnt(F27,2),cnt(F27,5),cnt(F27,10)],[20,4,5,20]);
assert.deepEqual([F81.points.length,cnt(F81,2),cnt(F81,5),cnt(F81,15)],[75,1,25,75]);
const A=F81.points.filter(Q=>Q&&F81.scalar(Q,5)===null&&JSON.stringify(F81.frob(Q))===JSON.stringify(F81.scalar(Q,3)));
assert.equal(A.length,4);
assert.deepEqual(F27.points.filter(a=>JSON.stringify(a)===JSON.stringify(F27.frob(a))).length,5);
console.log('quadratic-translated model Q exemplars over F81',A);
const X=R(4).flatMap(x=>R(5).flatMap(s=>R(5).map(t=>[x,s,t])));
const pi=([x,s,t])=>[x===0?0:1+x%3,s,(3*t)%5];
const checked=new Set(),data={};
for(const x of X){if(checked.has(String(x)))continue;let m=0,u=x;
 do{checked.add(String(u));m++;u=pi(u);}while(String(u)!==String(x));
 data[m]=(data[m]||0)+1;
}
assert.deepEqual(data,{1:5,3:5,4:5,12:5});
function orders(){
 let u=2n,v=-1n,d=[u,v];for(let n=2;n<=12;n++){[u,v]=[v,-v-3n*u];d.push(v);}return d;
}
const ts=orders();assert.deepEqual([ts[3],ts[4],ts[3]+3n*ts[1]],[8n,7n,5n]);
console.log('trace at degree twelve and point count',String(ts[12]),String(3n**12n+1n-ts[12]));
function T(x){return x%2?3*x-1:x/2;}
assert.deepEqual(R(6).reduce(a=>(a.push(T(a.at(-1))),a),[27]),[27,80,40,20,10,5,14]);
for(let k=1;k<=10;k++){
 const n=(5*4**k+1)/3;
 let z=T(n);assert.equal(z,5*4**k);for(let j=1;j<2*k-1;j++)z=T(z);assert.equal(z,20);
}
console.log('all finite-field, clock, and minus-tail controls verified');

const Y=R(20), tau=i=>5*Math.floor(i/5)+(i+1)%5;
const bphase=i=>5*((Math.floor(i/5)+1)%4)+(2*(i%5))%5;
const Z=new Set();
for(const j of R(4))for(const k of R(5)){
 let i=0;for(let l=0;l<j;l++)i=bphase(i);for(let l=0;l<k;l++)i=tau(i);Z.add(i);
}
assert.equal(Z.size,20);
for(const i of Y)assert.equal(bphase(tau(i)),tau(tau(bphase(i))));
assert([0,1,2,3,4].every(x=>Math.floor(bphase(x)/5)===1));
