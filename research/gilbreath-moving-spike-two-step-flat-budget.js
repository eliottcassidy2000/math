"use strict";
const want=[1,2,3,5,7,10,14,20,27],B=[0,1,2];for(let d=3;d<=9;d++)B.push(B[d-1]+B[d-3]+1);
let out=[],cases=0;
for(let d=1;d<=9;d++){
 const M=2**(d+1),a=new Int32Array(d+1);
 let max=-1,witness;
 for(let u=0;u<M;u++)for(let b=0;b<M;b++){
  for(let j=0;j<=d;j++)a[j]=(b>>j)&1;
  let s=u;
  for(let t=1;t<=d;t++){
   for(let j=0;j<=d-t;j++){const l=(s>>j)&1,r=(s>>(j+1))&1,x=a[j],y=a[j+1];a[j]=l===r?Math.abs(x-y):l?x-y:y-x}
   s^=s>>1;
  }
  if((s&1)&&-a[0]>max){max=-a[0];witness=[u,b]}
  cases++;
 }
 if(max!==want[d-1]||max>B[d])throw Error(JSON.stringify({d,max,witness}));
 out.push({d,max,upper:B[d],witness});
}
console.log({cases,out});