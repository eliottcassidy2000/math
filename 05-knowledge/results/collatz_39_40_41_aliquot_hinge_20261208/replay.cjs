"use strict";
const A=(x,y)=>{if(x!==y)throw Error(x+" != "+y);};
const sigma=n=>{let r=0n;for(let d=1n;d*d<=n;d++)if(n%d===0n)r+=d+(d*d===n?0n:n/d);return r;};
const s=n=>sigma(n)-n;
A(s(81n),40n); A(s(27n),13n); A(sigma(39n),56n); A(sigma(20n),sigma(41n));
A(s(20n),22n); A(s(40n),50n); A(s(40n)-2n*s(20n),6n); A(s(50n),43n);
for(let k=1n;k<=12n;k++)A(s(5n*2n**k),7n*2n**k-6n);
for(let h=1n;h<=8n;h++){const n=3n**h,c=(3n*n-1n)/2n;A(s(3n*n),c);A(c,3n*s(n)+1n);if(h%2n===1n){const m=c/2n;if(h%4n===3n)A(m%20n,0n);}}
const trace=[];for(let x=27;x!==20;x=x%2?3*x+1:x/2)trace.push(x);
A(trace[2],41);A(trace.slice(-4).join(","),"53,160,80,40");
console.log("PASS: ternary ledger, signed first steps, aliquot doubling, and actual + orbit rejoining at 40");
