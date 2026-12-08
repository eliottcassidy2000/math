"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},pos=x=>Math.max(x,0);
function permutations(x){
 if(!x.length)return [[]];
 return x.flatMap((y,i)=>permutations(x.filter((_,j)=>i!==j)).map(a=>[y,...a]));
}
const plan=[1,2,4,7,8],supply=[2,3,5,6,10];
const count=(a,t)=>a.filter(x=>x<=t).length;
const late=(a,b,t)=>a.filter((v,i)=>v<=t&&t<b[i]).length;
const cuts=[...new Set([...plan,...supply])].sort((a,b)=>a-b);
for(const p of permutations(supply))for(const t of cuts){
 const lower=pos(count(plan,t)-count(supply,t));
 ck(late(plan,p,t)>=lower&&late(plan,supply,t)===lower,"pointwise optimal coupling");
}
const bound=(a,b,x)=>a.reduce((w,y,i)=>w+pos(1/Math.max(y,x)-1/b[i]),0);
function integ(a,b,x){
 return cuts.slice(0,-1).reduce((s,t,i)=>{
  const l=Math.max(t,x),h=cuts[i+1];
  return s+(l<h?late(a,b,t)*(1/l-1/h):0);
 },0);
}
for(let x=1;x<=12;x++)ck(Math.abs(integ(plan,supply,x)-bound(plan,supply,x))<1e-12,"tail cost identity");
const phi=4,Z=20,rec=[7,13,21,27,38,42],weights=[3,1,2,1,4,3];
function area(l,h,M){return (pos(h-phi*M)**2-pos(l-phi*M)**2)/(2*phi);}
let M=0,A=0,last=0;
for(let i=0;i<=rec.length;i++){
 const b=i<rec.length?rec[i]:80,l=Math.max(last,Z),h=Math.min(b,2*Z);
 if(l<h)A+=area(l,h,M);
 if(i<rec.length)M+=weights[i];last=b;
}
let appr=0;
for(let i=0;i<20000;i++){const t=Z+(i+.5)/1000;const m=rec.reduce((s,a,i)=>s+(a<=t?weights[i]:0),0);appr+=pos(t/phi-m)/1000;}
ck(Math.abs(A-appr)<1e-8,"rectified area from exact slots");
console.log({pairs:plan.map((x,i)=>[x,supply[i]]),allPermutationsChecked:120,tailAt4:bound(plan,supply,4),exactDebtArea20to40:A});
