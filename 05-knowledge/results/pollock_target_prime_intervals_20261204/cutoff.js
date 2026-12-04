
"use strict";
const assert=require("node:assert/strict");
const S=10n**15n,D=2n**49n;
function ceil(a,b){return a>=0n?(a+b-1n)/b:a/b;}
function floor(a,b){return -ceil(-a,b);}
const hi=(a,b)=>ceil(a*S,b),lo=(a,b)=>floor(a*S,b);
function close(a,b){
  const x=lo(a-b,a+b),y=hi(a-b,a+b);let l=x,h=y,L=0n,H=0n;
  for(let i=1n;i<40n;i+=2n){L+=2n*l/i;H+=ceil(2n*h,i);l=l*x*x/(S*S);h=ceil(h*y*y,S*S);}
  return [L,H+1n]; // omitted tail < 10^-15 for normalized a/b <= 2.
}
const [l2,h2]=close(2n,1n);
function log(a,b=1n){
 if(a<b){const [l,h]=log(b,a);return [-h,-l];}
 let j=0n;while(a>=2n*b){b*=2n;j++;}
 const [L,H]=close(a,b);return [L+j*l2,H+j*h2];
}
const H=(a,b)=>log(a,b)[1], L=(a,b)=>log(a,b)[0];
// Same class-number factor already certified in the two-bound packet
// at epsilon 26/10^7. C=12 eps/(9*(22/7))=2184/1980000000.
const Cn=2184n,Cd=1980000000n;
const q=561471198144853n,w=263118330287732n,g=16342n, GN=10000000n;
const e=26n,E=10000000n,t=24000n,h=354000n;
assert(H(q,D)+ceil(g*H(5n),GN)<0n);
const r=ceil(S*((GN-g)*(t+2n)*E-GN*t*E+e*GN*(2n*t)),GN*(2n*t)*E);
const eta=lo(E*2000000n-t*e*2000000n-t*E,t*E*2000000n);
const psi=lo((17n*5000n-293n*256n)*E-e*5000n*256n,256n*5000n*E);
assert(r<0n && eta*(h+12510n)>10n*S && psi*(h+12n)>7n*S && h>3n*t);
const b=H(6n*17280n*D*Cd,w*Cn)+r*h,A=H(96n*Cd,Cn);
const terms=[
  H(2n)+b,
  b+A+hi(6873n,100n)-L(40320n)+H(836n*61n*79n,100000n*100n*1000n)+10n*H(h+12510n)-eta*h,
  b+A+hi(7118n,100n)-2n*L(24n)+H(63n,1000n)+2n*H(6084n,10000n)+9n*H(h+12510n)-eta*h,
  b+A+2901n*S+7n*H(h+12n)-psi*h
];
assert(terms.slice(0,3).every(x=>x<-10n*S));
assert(terms[3]<-S); // 3e^-10+e^-1<1 by Taylor lower bounds.
// Five-residue port verification for the three additional target residues.
const O=x=>x*(2*x*x+1)/3,mod=(x,m)=>(x%m+m)%m;
const abc=[19,23,27],p=abc.reduce((a,b)=>a*b);
for (const [n,t] of [[0,2],[1,2],[4,3]]) {
 const b=2*abc.reduce((s,h)=>s+O(h*t),0);
 const inv=[1,2,3,4].find(i=>i*4*t%5===1);
 for(let a=0;a<5;a++)assert([a,a+16*t].some(u=>[1,4].includes(mod(p*(n-b-O(u))*inv,5))));
}
const S3=abc.reduce((s,x)=>s+x**3,0),S1=abc.reduce((s,x)=>s+x,0);
assert(3*73519>4*S3+2*32**3+2*S1+32+12);
assert(3*79047<4*S3+12*19**3);
console.log("19,23,27 norm cutoff 354000; log ceilings (millis):",terms.map(x=>String(ceil(x*1000n,S))));
