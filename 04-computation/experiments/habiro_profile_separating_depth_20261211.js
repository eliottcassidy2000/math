// node habiro_profile_separating_depth_20261211.js
'use strict';
const cases=[[3,[1,1,1]],[3,[2,1]],[3,[2,2]],[3,[3,2,1]],[5,[1,1]],[5,[2,2]]];
let checks=0;
for(const [p,a] of cases){
 const M=a.map(x=>p**x),D=p**(Math.max(...a)-1),top=a.flatMap((x,i)=>M[i]===p*D?[i]:[]);
 const all=Array.from({length:M.reduce((x,y)=>x*y,1)},(_,i)=>M.map(m=>{const j=i%m;i=(i-j)/m;return j;}));
 const low=(x,i)=>x[i]%p,y=(x,i)=>Math.floor(x[i]/(M[i]/p))%p;
 const term=(x,i)=>a[i]===1?low(x,i)**2:y(x,i)*low(x,i);
 function rankMark(x,simul){
  if(!simul)return [M.reduce((s,_,i)=>s+term(x,i),0)%p];
  const f=top.map(i=>y(x,i));for(let i=0;i<a.length;i++)if(!top.includes(i))f[0]=(f[0]+term(x,i))%p;return f;
 }
 for(const t of all)if(t.some(Boolean)&&t.every((x,i)=>p*x%M[i]===0)){
  for(const mode of [0,1]){
   if(!all.some(x=>rankMark(x,mode).join()!==rankMark(x.map((v,i)=>(v+t[i])%M[i]),mode).join()))throw Error([p,a,t,mode]);
   checks++;
  }
 }
}
console.log({checks});
