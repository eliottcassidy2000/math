"use strict";
function find(target,s){
 const k=Math.ceil((s+1)/2)+1,L=s+1-k,lim=2**L;
 const w=Array.from({length:s+1},(_,i)=>i<s?2**(s-i):0);
 const residual=new Int32Array(lim),rev=new Int32Array(lim);
 for(let m=1;m<lim;m++)rev[m]=(rev[m>>1]>>1)|((m&1)<<(L-1));
 let min=0,max=0;
 for(let m=1;m<lim;m++){const j=31-Math.clz32(m),prev=m^(1<<j);
  residual[m]=residual[prev]+w[k+j]-(rev[prev]>>(L-j))-(j?((prev>>(j-1))&1):0);
  min=Math.min(min,residual[m]);max=Math.max(max,residual[m]);
 }
 let found=null,leaves=0,tries=0;
 function go(i,c,b,h,M){
  if(h+2**(s-i+1)-1<target)return false;
  if(i===k){
   leaves++;
   const lo=c?Math.max(0,Math.ceil((h-target+min-1)/c)):0;
   const hi=c?Math.min(lim-1,Math.floor((h-target+max)/c)):lim-1;
   for(let m=lo;m<=hi;m++){
    tries++;
    if(h-c*m+residual[m]-(b&&(m&1)?1:0)===target){
      found=Array.from({length:s+1},(_,j)=>j).filter(x=>x<k?M>>x&1:m>>(x-k)&1);
      return true;
    }
   }
   return false;
  }
  return go(i+1,2*c+1,1,h+w[i]-c-b,M+2**i)||go(i+1,2*c,0,h,M);
 }
 go(0,0,0,1,0);return {s,leaves,tries,found};
}
for(const [N,s] of [[274177,18],[6700417,23]]){const r=find(N,s);if(!r.found)throw Error("positive control");console.log(r);}
for(let s=45;s<=49;s++){const r=find(67280421310721,s);if(r.found)throw Error("unexpected witness");console.log(r);}
