"use strict";
const p=5,e=2*p-2;
const mod=x=>(x%p+p)%p;
const gcd=(x,y)=>y?gcd(y,x%y):x;
const L=Array.from({length:e},(_,i)=>i+1).reduce((l,i)=>l*i/gcd(l,i),1);
function model(poly) {
 const d=poly.length,q=p**d;
 const vec=x=>Array.from({length:d},()=>{const v=x%p;x=Math.floor(x/p);return v;});
 const enc=v=>v.reduceRight((n,c)=>p*n+mod(c),0);
 const add=(a,b)=>enc(vec(a).map((x,i)=>x+vec(b)[i]));
 function mul(a,b){const x=vec(a),y=vec(b),c=Array(2*d-1).fill(0);x.forEach((v,i)=>y.forEach((w,j)=>c[i+j]=mod(c[i+j]+v*w)));for(let i=c.length-1;i>=d;i--)poly.forEach((v,j)=>c[i-d+j]=mod(c[i-d+j]-v*c[i]));return enc(c.slice(0,d));}
 function pow(a,n){let b=1;for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b;}
 // Irreducibility of the chosen quadratic and cubic follows from absence of roots over F5.
 if(Array.from({length:p},(_,x)=>mod(x**d+poly.reduce((c,v,i)=>c+v*x**i,0))).includes(0))throw Error("reducible");
 const coeff=xs=>xs.reduce((a,x)=>{const b=Array(a.length+1).fill(0);a.forEach((v,i)=>{b[i]=add(b[i],mul(mul(4,x),v));b[i+1]=add(b[i+1],v);});return b;},[1]);
 for(let start=0;start<=q-e;start++){
  const xs=Array.from({length:e},(_,i)=>start+i); const c=coeff(xs);
  if(c[p-1]) {
   for(const x of xs)if(pow(x,q)!==x||c.reduceRight((v,w)=>add(mul(v,x),w),0)!==0)throw Error("root check");
   return {d,xs,c};
  }
 }
 throw Error("no marked subset");
}
const a=11;
const eligible=Array.from({length:22},(_,i)=>i+1).filter(b=>gcd(b,a)>1);
if(L!==840||JSON.stringify(eligible)!=="[11,22]")throw Error("field-degree example");
console.log({p,L,roughDepth:a,eligible,witnesses:[model([2,0]),model([1,1,0])]});
