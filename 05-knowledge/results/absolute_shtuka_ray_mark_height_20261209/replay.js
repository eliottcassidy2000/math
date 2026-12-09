"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+10n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
function pow(a,k,p){let r=[1n,0n];while(k){if(k&1n)r=mul(r,a,p);a=mul(a,a,p);k>>=1n}return r}
const eq=(a,b)=>String(a)===String(b);
const p=19n,eps=[19n,6n];
const checks=[];for(let k=1;k<=14;k++){
const m=p**BigInt(k),L=4n*m/p;
assert(eq(pow(eps,L,m),[1n,0n])&&!eq(pow(eps,L/2n,m),[1n,0n]),'order retains 4');
if(k>1)assert(!eq(pow(eps,L/p,m),[1n,0n]),'order retains 19 power');
checks.push({k,L:String(L),leastHalfPower:String(L/2n)});
}
console.log(JSON.stringify(checks));