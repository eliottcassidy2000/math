"use strict";
function abs(x){return Math.abs(x)}
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function verify(U,E,wantCount){
 const n=U*U+1, B=Math.floor(Math.sqrt(E));let min=Infinity,count=0;
 const i=(a,b)=>((a-b*U)%n+n)%n;
 for(let a=-B;a<=B;a++)for(let b=-B;b<=B;b++)
 for(let c=-B;c<=B;c++)for(let d=-B;d<=B;d++){
   const e=a*a+b*b+c*c+d*d;if(e>E)continue;
   const A=i(a,b),B0=i(c,d);
   if(gcd(B0,n)!==1||(A*A-B0*B0)%n===0&&(A===B0||A+B0===n)||((A*A-B0*B0)%n!==0))continue;
   if(e<min){min=e;count=1;}else if(e===min)count++;
 }
 if(min!==E||count!==wantCount)throw Error("energy census "+[U,min,count]);
 return [n,min,count];
}
console.log([verify(8,9,16),verify(18,19,16),verify(38,147,16)]);
