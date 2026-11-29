'use strict';
const assert=require('node:assert/strict'),F=x=>(x*x*x-x)/6;
const signs=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
const S=(a,k)=>a.reduce((s,x)=>s+x**k,0),H=a=>a.reduce((s,x)=>s+F(x),0);
function pair(u,v,g,t){
 return [-1,1].map(w=>signs.map(([a,b,c])=>t+(-g+a*u+b*v+c*w)/2).concat(t+2*g));
}
function N(x){if(x<0)return 0;let r=0;for(let a=-Math.floor(Math.sqrt(x));a*a<=x;a++)r+=1+2*Math.floor(Math.sqrt(x-a*a));return r;}
function count(x){
 let c=0,d=0;const labels=new Set;
 for(let u=1;2*u*u<=x;u+=2){
  ++d;
  for(let v=u;u*u+v*v<=x;v+=2){++c;labels.add(u*v);}
 }
 return [c,d,labels.size];
}
for(let x=0;x<=2000;x++){
 const [c,d]=count(x);
 assert.equal(8*c-4*d,N(x/2)-N(x/4));
 let s=0;for(let y=x;y>=1;y/=2){const [r,e]=count(2*y);s+=8*r-4*e;}
 assert.equal(s,N(x)-1);
}
for(let q=1;q<=1001;q+=2){
 let smallest=Infinity,closest=null,cm=Infinity;
 for(let u=1;u*u<=q;u+=2)if(q%u===0){
  const v=q/u;
  if(u*u+v*v<cm){cm=u*u+v*v;closest=[u,v];}
  for(const g of [1,-1]){
   const a=(u+v)/2,t=Math.max(a+(g+5)/2,2-2*g);
   const [x,y]=pair(u,v,g,t);
   assert(x.concat(y).every(z=>z>=2));assert(pair(u,v,g,t-1).flat().some(z=>z<2));
   assert.equal(S(x,1),S(y,1));assert.equal(S(x,2),S(y,2));assert.equal(H(y)-H(x),q);
   smallest=Math.min(smallest,H(x));
  }
 }
 if(q===1){assert.equal(smallest,65);continue;}
 const [u,v]=closest,a=(u+v)/2;
 assert.equal(smallest,F(2*a+2)+F(u+3)+F(v+3)+1+F(a));
}
for(const [x,expected] of [[18,[9]],[50,[7,25]],[98,[49]]]){
 const v=[];for(let a=1;2*a*a<=x;a+=2)for(let b=a;a*a+b*b<=x;b+=2)if(a*a+b*b===x)v.push(a*b);
 assert.deepEqual(v,expected);
}
for(const x of [2000,10000,100000,1000000])console.log(x,count(x));
