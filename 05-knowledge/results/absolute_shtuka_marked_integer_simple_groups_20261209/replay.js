"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const abs=x=>x<0n?-x:x;
const mod=(x,q)=>(x%q+q)%q;
function mul(a,b,q){return [a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]].map(x=>mod(x,q))}
const I=[1n,0n,0n,1n], S=[0n,-1n,1n,0n], T=[1n,1n,0n,1n],pows=[];
const eq=(a,b)=>String(a)===String(b);
for(const p of [5n,7n,11n,13n,23n,89n]) {
 let q=1n,r=0n;
 for(let k=1;k<=8;k++){
  const prev=q;q*=p;
  const R=mul(S,T,q),R3=mul(mul(R,R,q),R,q);
  assert(eq(R3,[q-1n,0n,0n,q-1n]),'R order 3 projectively');
  const h=[1n,prev,0n,1n]; assert(!eq(h,I),'T last kernel step');
  r=(1n-(-p)**BigInt(k))/(p+1n);
  assert(mod((p+1n)*r,q)===1n&&2n*abs(r)<q,'balanced boundary');
  pows.push([String(p),k]);
 }
}
console.log(JSON.stringify({checked:pows.length,sharpLimit:'1/(p+1)'}));