
"use strict";
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function gcd(a,b){return b?gcd(b,a%b):a;}
const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
function read(n){
 const D=div(n),fib=new Map();let s=0,tangent=0;
 for(const d of D)for(let k=0;k<d;k++){
  const g=gcd(k,d), key=[k/g,d/g].join(",");
  fib.set(key,(fib.get(key)??0)+1);s++;
 }
 eq(fib.size,n);eq(s,D.reduce((a,b)=>a+b,0));
 for(const [k,c] of fib){let q=Number(k.split(",")[1]);eq(c,div(n/q).length);}
 for(let k=0;k<n;k++)if(gcd(k,n)*gcd(k+1,n)===n)tangent++;
 eq(tangent,2**D.filter(d=>d>1&&div(d).length===2).length);
 return {D,s,tangent,fib};
}
for(let n=2;n<=180;n++)read(n);
const r=read(121),s=read(13);eq([r.s,s.s,r.tangent,s.tangent],[133,14,2,2]);eq([r.fib.get("0,1"),r.fib.get("1,11"),r.fib.get("1,121")],[3,2,1]);
for(const h of [3,5,7,9]){
 const R=(3**h-1)/2,b=(R-1)/2,H=[2*R+1,b,b,2];let d=div(R);
 const sig=H[0]-H[1]-H[2]+H[3];eq(sig,R+4);
 eq(4*d.reduce((x,y)=>x+y,0)-3*R-sig,4*d.filter(x=>x!==1&&x!==R).reduce((x,y)=>x+y,0));
 for(const q of d.filter(x=>x>1)){let t=1,k=0;do{t=t*3%q;k++;}while(t!==1);if(div(h).length===2)eq(k,h);}
}
const fibs=[1,2,3,5,8,13,21,34,55,89,144,233];
function Z(n){let r=[];for(let i=fibs.length-1;i>=0;i--)if(fibs[i]<=n){n-=fibs[i];r.push(fibs[i]);}return r;}
eq(Z(11),[8,3]);eq(Z(121),[89,21,8,3]);
console.log("PASS: Ford fibers, uniform-grid tangencies, repunit reads and Zeckendorf rows");
