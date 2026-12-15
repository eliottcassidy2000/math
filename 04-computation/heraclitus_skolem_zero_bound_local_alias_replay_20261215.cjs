"use strict";
const ok=(v,m)=>{if(!v)throw Error(m)};
const P=n=>(n*n*n-19n)*(n*n+3n);
function step(a,b){return 3n*b-a}
for(let m=1;m<=500;m++){
 const M=BigInt(m);
 ok(Array.from({length:m},(_,i)=>BigInt(i)*1n+3n).some(k=>P(k)%M===0n),"CRT witness up to 500");
 let a=1n,b=3n,j=0;
 do{[a,b]=[b%M,step(a,b)%M];a=(a+M)%M;b=(b+M)%M;j++;ok(j<=m*m,"invertible period");}while(a!==1n%M||b!==3n%M);
 ok(a===1n%M&&(3n*a-b)%M===0n,"backward zero on cycle");
}
function mul(A,B){let c=Array(A.length+B.length-1).fill(0n);A.forEach((x,i)=>B.forEach((y,j)=>c[i+j]+=x*y));return c}
const pow=(A,n)=>Array.from({length:n}).reduce(x=>mul(x,A),[1n]);
let l=2n,k=3n, vals=[];
for(let n=0;n<100;n++){vals.push(P(BigInt(n)+3n)*l);[l,k]=[k,step(l,k)]}
const coeff=pow([1n,-3n,1n],6);
for(let n=0;n+12<vals.length;n++)ok(coeff.reduce((a,c,j)=>a+c*vals[n+j],0n)===0n,"order 12");
for(let B=0;B<14;B++)for(let p=1;p<14;p++){
 const d=B+1+p;
 for(let s=0;s<d;s++){
  let init=Array(d).fill(1);init[s]=0;
  for(let k=0;k<d*4;k++)ok(init[k<d?k:B+1+(k-B-1)%p]===(k<d?(k===s?0:1):((s>B&&(k-s)%p===0)?0:1)),"prefix-tail witness");
 }
}
console.log({moduli:500,unimodularOrder:12,oracleBoxes:182});
