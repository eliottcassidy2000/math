"use strict";
const mod=(x,q)=>(x%q+q)%q;
function strat(q) {
 const sqrt=Array(q).fill(-1), chi=Array(q).fill(-1), inv=[0,1];sqrt[0]=0;chi[0]=0;
 for(let j=1;j<q;j++){sqrt[j*j%q]=j;chi[j*j%q]=1;if(j>1)inv[j]=mod(-Math.floor(q/j)*inv[q%j],q);}
 const L=Array(q).fill(0);
 let len=0;
 for(let k=2*q-1;k>=0;k--){const z=chi[k%q];len=z?(len&&z===-chi[(k+1)%q]?len+1:1):0;if(k<q)L[k]=len;}
 let A=Math.max(...L),T=[];for(let k=0;k<q;k++)if(L[k]===A)T.push(k);
 let max=[0], tight=0, caps=[], D1=0, total=0;
 for(let D=1;D<=(q-1)/2;D++){
  const x=D*D*inv[2]%q,k0=mod((-1+2*D)*inv[4%q],q);
  let M=[],head=0, J=Array(q);
  const F=j=>j+D*Math.max(0,L[j*inv[D]%q]-1);
  if(q===3)continue;
  for(let j=0;j<q+D-1;j++){
   const f=F(j);
   while(M.length>head&&M.at(-1)[1]>=f)M.pop();
   M.push([j,f]);
   while(M[head][0]<=j-D)head++;
   if(j>=D-1)J[j-D+1]=M[head][1]-(j-D+1);
  }
  let best=0, run=0, independent=0;
  for(let j=2*q-1;j>=0;j--){
   const u=j%q, actual=chi[u]*chi[(u+D)%q]===-1;
   run=actual?run+1:0;
   if(j<q&&J[u]!==run)throw Error(JSON.stringify([q,D,u,J[u],run]));
   if(j<q)independent=Math.max(independent,run);
  }
  let r=0,s=0;for(let j=0;j<2*q;j++){s=(L[j*inv[D]%q]===A)?s+1:0;r=Math.max(r,s);}
  const bound=(A-2)*D+Math.min(D,r);
  if(independent>bound)throw Error('bound');
  if(D<=12)caps.push([D,independent,bound]);
  if(D===1)D1=independent;
  function roots(k){
   let b=mod(-1-4*k,q),s=sqrt[mod(b*b-8*x,q)];
   if(s<0)return null;let a=mod((-b+s)*inv[2],q),c=mod((-b-s)*inv[2],q);
   return [Math.min(a,c),Math.max(a,c)];
  }
  for(let u=0;u<q;u++){
   const t=J[u],k=mod(u+k0,q), prev=roots(mod(k-1,q));
   const here=roots(k);
   if(here)best=Math.max(best,here[1]-here[0]-1);
   if(prev){const next=roots(mod(k+t,q));if(!next)throw Error('boundary');best=Math.max(best,q*(t+1)+next[0]-prev[1]-1);}
   total++;
  }
  if(best>max[0])max=[best,x,D,independent];
 }
 return {q,A,T,caps,max,D1,total};
}
const all=[23,127,509,1009,2003,4001].map(strat);
const want=[221,1541,7657,17063,44207,94651];
if(all.some((z,i)=>z.max[0]!==want[i]))throw Error(JSON.stringify(all));
console.log(all);
