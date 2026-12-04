
"use strict";
const assert=require("node:assert/strict");
function icbrt(n){
 let h=1n<<BigInt(Math.ceil(n.toString(2).length/3)+1),l=0n;
 while(h-l>1n){const x=(l+h)/2n;if(x**3n<=n)l=x;else h=x;}
 return l;
}
function scaleWindow(N){
 const H=BigInt(N.toString(2).length),s=Number(N%5n),t=[2,2,2,3,3][s];
 const [A,B]=s===2||s===3?[88000n,92000n]:[75000n,78000n];
 const r=t===2?1n:3n,base=B*H**24n;
 const fits=i=>N>=(base<<(3n*(r+4n*i)));
 if(!fits(0n))return null;
 let l=0n,h=1n;
 while(fits(h))h*=2n;
 while(h-l>1n){const j=(l+h)/2n;if(fits(j))l=j;else h=j;}
 const k=r+4n*l, dyad=1n<<(3n*k);
 return {k,min:icbrt(N/(B*dyad))+1n,max:icbrt(N/(A*dyad)),pmod5:1n};
}
function pow(a,e,m){let v=1n;while(e){if(e&1n)v=v*a%m;e>>=1n;a=a*a%m;}return v;}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
for(const [A,B] of [[75000n,78000n],[88000n,92000n]]){
 assert(100n**3n*B>101n**3n*A);
 assert(100n**3n*B<103n**3n*A);
 assert(100n*125n**3n*B>101n*126n**3n*A);
 assert(B*512n<2n**26n);
}
const N=473766018126924014931165321349182141192507249851278210186664537783623645628500317484521927853979605028670753727417046970288301614551682542n;
const p=18283907270250111959041n,D=-4n*(2n+243n*N*N),F=2n**37n;
const w=scaleWindow(N);assert(w.k===73n && w.min<=p && p<=w.max && p%5n===1n);
assert(F*F>p && p-1n===133032934320n*F);
assert(pow(7n,p-1n,p)===1n);
assert(gcd(pow(7n,(p-1n)/2n,p)-1n,p)===1n);
assert(pow((D%p+p)%p,(p-1n)/2n,p)===p-1n);
const T=2n**w.k*p;
assert(88000n*T**3n<=N && N<=92000n*T**3n && T%5n===N%5n);
console.log("Certified movable scale:",w,"prime",p,"T",T);
if(process.argv[2])console.log(scaleWindow(BigInt(process.argv[2])));
