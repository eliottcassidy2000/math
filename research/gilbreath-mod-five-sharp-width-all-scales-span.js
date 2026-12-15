
"use strict";
const x=[0,1,2,3,4,5,5,4,3,2,1,0],P=[3,5,7,11,13];
function shape(w){let a=[0],i=0;for(let z of x)a.push(a.at(-1)+(z?(w>>i++&1?z:-z):0));const m=Math.min(...a);return a.map(v=>v-m)}
function ok(z,s,m,p){let a=0,S=new Set([0]);for(let v of z){a=(a+2*(m+s*v))%p;S.add(a)}return S.size<p}
let min=Infinity,mod3=[],unit=[],count=[0,0,0],winner=[],two=[];
for(let w=0;w<1024;w++){
 const z=shape(w),T=z.reduce((a,b)=>a+b);
 min=Math.min(min,T);
 const good=p=>Array.from({length:p},(_,m)=>m).filter(m=>ok(z,1,m,p));
 const c=P.map(good);if(c[0].length)mod3.push([w,T,c[0]]);
 if(c.every(a=>a.length))count[0]++;
 if(c.slice(1).every(a=>a.length))count[1]++;
 if(c.slice(2).every(a=>a.length))count[2]++;
 for(let s=1;13+s*T<=101;s++)for(let m=1;13*m+s*T<=101;m++){
  if(s===2&&ok(z,s,m,3))two.push([w,s,m,2*(13*m+s*T),P.filter(p=>!ok(z,s,m,p))]);
  if(P.every(p=>ok(z,s,m,p)))winner.push([w,s,m,2*(13*m+s*T)]);
 }
}
if(min!==25||count.join()!=="16,752,1024"||JSON.stringify(two)!=="[[87,2,3,202,[5]]]"||JSON.stringify(winner)!=="[[808,1,3,202],[940,1,3,202]]")throw Error("census");
console.log({min,mod3,count,winner,two});
