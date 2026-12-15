'use strict';
console.log((()=>{
const assert=(x,s)=>{if(!x)throw Error(s)};
const mod=(a,m)=>(a%m+m)%m;
const v=(x)=>x===0?Infinity:Math.log2(Math.abs(x)&-Math.abs(x));
const inv=(a,m)=>{let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return mod(x,m)};

let checked=0;
for(let n=4;n<=7;n++){const M=2**n;
for(let p=3;p<M;p+=4){
 const actual=new Map(), expected=new Map(),key=(x,y)=>x+":"+y;
 const vcap=x=>Math.min(n,v(x));
 for(let l=1;l<M;l+=8){const k=key(vcap(l-1),vcap(l+p));expected.set(k,(expected.get(k)||0)+1);}
 for(let a=1;a<M;a+=8)for(let b=0;b<M;b+=2)for(let c=0;c<M;c+=8){
  const d=mod((p+b*c)*inv(a,M),M);
  const jp=vcap(((a-1)*(d-1)-b*c)/2), jm=vcap(((a+1)*(d+1)-b*c)/2);
  const k=key(jp,jm);actual.set(k,(actual.get(k)||0)+1);checked++;
 }
 assert(actual.size===expected.size&&[...expected].every(([k,x])=>actual.get(k)===x*(M/2)*(M/8)),JSON.stringify({n,p}));
}}
return checked;
})());
