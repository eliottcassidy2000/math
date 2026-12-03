"use strict";
const assert=require("node:assert/strict");
function isqrt(n){
 if(n<2n)return n;
 let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}
}
function g(n){return n===0n?0n:(3n*n-isqrt(5n*n*n)-1n)/2n;}
function sumG(n){
 let ans=0n;
 while(n>0n){const k=g(n);ans+=k*(n+1n)-3n*k*(k+1n)/2n;n=k;}
 return ans;
}
function color(n){
 if(g(n+1n)>g(n))return "A";
 if(g(n+2n)>g(n+1n))return "C";
 return "B";
}
const beat=m=>3n*m-g(m)-1n;
function aa(n){
 if(n<2n)return 0n;
 const m=g(n+2n);
 if(m<2n)return 0n;
 const h=beat(m);
 if(h!==n&&h!==n+1n)return 0n;
 const t=m-1n, aSum=3n*t*(t+1n)/2n-sumG(t)-t, low=t*h-2n*aSum;
 return h===n?t-low:low;
}
function lanes(n){
 if(n<2n)return {AA:0n,AC:0n,CC:0n,AB:0n,BC:0n,BB:0n};
 const v=aa(n),w=aa(n+1n),z=aa(n+2n),A=g(n),C=g(n+1n);
 return {AA:v,AC:w,CC:z,AB:A-v-w,BC:C-w-z,BB:n-1n-2n*(A+C)+v+2n*w+z};
}
function fibTables(X){
 const E=new Set(),O=new Set();
 let a=0,b=1;
 for(let i=1;b<=X+4;i++){(i%2?O:E).add(b);[a,b]=[b,a+b];}
 return [E,O];
}
if(process.argv[2]&&process.argv[2]!=="--check"){
 const n=BigInt(process.argv[2]);
 console.log(JSON.stringify({n,color:n>0n?color(n):null,lanes:lanes(n)},(_,v)=>typeof v==="bigint"?v.toString():v));
} else {
 const X=4000,V=Array.from({length:X+3},(_,n)=>n?color(BigInt(n)):"_"),[E,O]=fibTables(X);
 let AA={},BB={},AB={};
 for(let n=2;n<=X;n++){
  const T={AA:0,AC:0,CC:0,AB:0,BC:0,BB:0};
  for(let a=1;a<n;a++){
   const x=V[a],y=V[n-a];
   if(x===y)T[x+y]++;
   else if(x==="A")T[x+y]++;
   else if(x==="B"&&y==="C")T.BC++;
  }
  const Q=lanes(BigInt(n));
  for(const t of Object.keys(T))assert.equal(Q[t],BigInt(T[t]));
  const N=BigInt(n),idealA=V[n]!=="B",idealAB=V[n]!=="C",idealB=V[n]==="B"||V[n+2]==="B";
  assert.equal(T.AA>0,idealA&&!O.has(n)&&!E.has(n+2));
  assert.equal(T.AB>0,idealAB&&!O.has(n+2)&&!E.has(n+1));
  assert.equal(T.BB>0,idealB&&!E.has(n)&&!O.has(n+4));
  if([7,21,35,55,63].includes(n))console.log(n,T);
 }
 for(let k=1;k<=20;k++){
  const words=new Set();
  for(let i=1;i<=X-k+1;i++)words.add(V.slice(i,i+k).join(""));
  assert.equal(words.size,k+2);
 }
}
