const assert=require('node:assert/strict');
let count=0, worst=0;
for(const a of [0.6,1,2,4])for(let n=2;n<=40;n++)for(let k=0;k<7;k++){
 const t=Array.from({length:n},(_,i)=>a*Math.log(i+1+(i%3)*k/20));
 const c=Array.from({length:n},(_,i)=>Math.sin((i+1)*(k+1)));
 assert(t.every((x,i)=>!i||x>t[i-1]));
 let energy=0;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)energy+=c[i]*c[j]*Math.exp(-Math.abs(t[i]-t[j]));
 let alternate=0;
 for(let i=0;i<n;i++){
   let v=0;
   for(let j=i;j<n;j++)v+=c[j]*Math.exp(t[i]-t[j]);
   alternate+=(i?1-Math.exp(2*(t[i-1]-t[i])):1)*v*v;
 }
 worst=Math.max(worst,Math.abs(energy-alternate));assert(Math.abs(energy-alternate)<1e-9);count++;
}
console.log(count+' pair-energy/innovation checks, maximum discrepancy '+worst);