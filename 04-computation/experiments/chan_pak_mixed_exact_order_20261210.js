// Finite inventory rails for the simultaneous exact-order constructor.
'use strict';
const units=[1,2,4,5,7,8],off=[],axis=[];
for(let d=0;d<9;d++)for(let u=0;u<9;u++)if(d%3&&u%3)off.push(9*d+u);else if(d%3||u%3)axis.push(9*d+u);
let checks=0;
for(const c of units)for(const rail of [off,axis])for(const start of rail){
   let f=Array.from({length:15},()=>new Set());f[0].add(start);
   for(let i=0;i<14;i++){
      let g=Array.from({length:15},()=>new Set());
      for(let k=0;k<=i;k++)for(let x of f[k]){
         const d=Math.floor(x/9),u=x%9,z=(d+2*c*u)%9,w=(d+c*u)%9;
         g[k].add(9*z+w);g[k+1].add(9*z+(2*w)%9);
      }
      f=g;
   }
   if(f[7].size!==36||rail.some(x=>!f[7].has(x)))throw Error('balanced base at '+c+' '+start);
   checks++;
}
for(let a=3;a<=100;a++)for(let N=8*(a+3)**2;N<8*(a+3)**2+50;N++)for(let e of [0,1]){
    const n=2*Math.round((N/(a+2.5)-e)/2)+e,k=N-(a+2)*n;
    if(n%2!==e||Math.abs(k-n/2)>a+2.5||k<7||k>n-7)throw Error('exact-cost allocation');
}
console.log(checks+' balanced mod-9 base checks; exact allocation for both parities');
