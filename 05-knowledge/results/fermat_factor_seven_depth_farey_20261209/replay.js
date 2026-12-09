"use strict";
function check(c,p,q){
 const ok=(v,s)=>{if(!v)throw Error(s);};
 const N=(1n<<c)+1n;
 ok(N===p*q,"product");
 const val=x=>{let t=0n;while(!(x%2n)){x/=2n;t++;}return t;};
 const t=val(p-1n),L=1n<<t,r=(p-1n)/L,s=(q-1n)/L,h=(r+s)/L,d=c-3n*t;
 ok(t===val(q-1n)&&L*h===r+s,"same depth and exact carry");
 ok(r*s+h===(1n<<(c-2n*t)),"second ledger");
 if(d>0n&&t>=2n*d)
  ok((c===10n&&p===25n&&q===41n)||(c===14n&&p===113n&&q===145n),"exception");
 return [t,r,s,h,d].map(String);
}
let count=0;
for(let c=2n;c<=24n;c++){
 const N=(1n<<c)+1n;
 for(let p=3n;p*p<=N;p+=2n)if(N%p===0n){check(c,p,N/p);count++}
}
const r=check(32n,641n,6700417n);
if(r.join()!=="7,5,52347,409,11")throw Error("F5 carry");
if(25n*409n-4n*2556n!==1n||25n*2556n+4n*409n!==65536n)throw Error("Farey determinant");
console.log({smallFactorPairs:count,F5:r});