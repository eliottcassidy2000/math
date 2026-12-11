'use strict';
function pop(x){let r=0;while(x){x&=x-1;r++;}return r;}
function run(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const C=Array.from({length:1<<(n-1)},(_,s)=>E.reduce((a,[i,j],k)=>a|((((s<<(1))>>i^(s<<1)>>j)&1)<<k),0));
 const sign=x=>E.reduce((a,[i,j],k)=>a|(((x>>i^x>>j)&1)<<k),0);
 const can=g=>{let a=0;for(let x=1;x<n;x++)if(g>>(x-1)&1)a|=1<<x;return g^sign(a);};
 const full=(1<<E.length)-1;
 const expected=new Set(E.map((_,i)=>can(1<<i)));
 const shell=new Set;let maxDist=-1,popExtra={};
 for(let g=0;g<=full;g+=(1<<(n-1))){
  let mx=0;for(const c of C)mx=Math.max(mx,pop(g^c));
  const D=E.length-mx;
  maxDist=Math.max(D,maxDist);
  if(2*mx-E.length===Math.floor(n/2)+2){
   shell.add(g);
   if(!expected.has(g)){
    for(const c of C)if(pop(g^c)===mx){
      const deg=Array(n).fill(0);E.forEach(([i,j],k)=>{if((g^c)>>k&1){deg[i]++;deg[j]++;}});
      const K=deg.sort((a,b)=>a-b).join();popExtra[K]=(popExtra[K]||0)+1;
    }
   }
  }
 }
 if(n>=4&&!Array.from(expected).every(g=>shell.has(g)))throw Error("missing one edit");
 return {n,maxDist,near:shell.size,extra:shell.size-expected.size,popExtra};
}
for(const n of [3,4,5,6,7])console.log(run(n));
