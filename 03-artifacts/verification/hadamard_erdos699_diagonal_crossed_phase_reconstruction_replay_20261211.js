const assert=require('node:assert/strict');
const primitive=x=>x<0?Math.exp(x):2-Math.exp(-x);
let shifts=[];
const mobius=n=>{let s=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return s;};
for(let m=1;m<=12;m++)for(let n=1;n<=12;n++)shifts.push([Math.log(n/m),mobius(n)/(m*n)**1.25]);
let tested=0,worst=0;
for(let i=-30;i<=30;i++)for(let j=0;j<=25;j++){
 const m=i/7,a=j/9;let full=0,rec=0;
 for(const [s,w] of shifts){
   const z=m-s, left=z-a,right=z+a;
   full+=w*Math.exp(-Math.max(Math.abs(z),a));
   rec+=w*Math.exp(-a)*(Math.exp(-Math.abs(left))+Math.exp(-Math.abs(right))+primitive(right)-primitive(left))/2;
 }
 worst=Math.max(worst,Math.abs(full-rec));assert(Math.abs(full-rec)<1e-11);tested++;
}
console.log(tested+' crossed-transport checks; largest floating error '+worst);