
"use strict";
const m=(x,n)=>((x%n)+n)%n;
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const crtDigit=x=>m(x-1,9)+1;
const word=(a,s,k=9)=>[a,m(a+3*s,k),m(a-3*s,k)];
const D=t=>t.map(x=>m(x+1,9)),U=t=>t.map(x=>m(2*x,9));
let V=[1,7,4],R=[];
for(let i=0;i<9;i++){R.push(Number(V.map(crtDigit).join("")));V=D(V);}
eq(R,[174,285,396,417,528,639,741,852,963]);
for(let x=0;x<9;x++)for(const s of [-1,1]){
 const M=word(x,s);eq(U(D(M)),D(D(U(M))));eq(U(M),word(m(2*x,9),-s));
 if(s===-1)eq(D(D(D(M))),[M[2],M[0],M[1]]);
}
const W=new Map();
for(let a=0;a<9;a++)for(const s of [-1,1]){const t=word(a,s);W.set(t.join(","),t);}
let cycles=[];
while(W.size){const a=W.values().next().value;let b=a,l=0;do{W.delete(b.join(","));b=U(b);l++;}while(b.join(",")!==a.join(","));cycles.push(l);}
eq(cycles.sort((a,b)=>a-b),[2,2,2,6,6]);
const S=[-1,5,-7].map(x=>m(-x,9));eq(S,[1,4,7]);
const Q=S.map(x=>m(1+6*((x-1)/3)**2,9));eq(Q,[1,7,7]);eq(Q.map(x=>8-x),[7,1,1]);eq(S.map(x=>m(x**3,9)),[1,1,1]);
for(let h=1;h<=12;h++){
 let n=3*h, split=false;
 for(let a=0;a<n;a++){
    const t=[a,m(a-h,n),m(a+h,n)];
    eq(m(t.reduce((s,y)=>s+y,0),n),m(3*a,n));
    eq(t.map(x=>m(x+h,n)),[t[2],t[0],t[1]]);
    if(a%h===1%h&&m(a*h,n)===0)split=true;
 }
 eq(split,gcd(h,3)===1);
}
console.log("PASS: Solfeggio 9-cycle, affine vortex orbits, quadratic folds and base-general phase carry");
