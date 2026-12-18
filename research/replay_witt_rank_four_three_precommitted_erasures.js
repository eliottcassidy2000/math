"use strict";
function scan(A){
 const n=A.length, r=4, f=15,mask=(1<<n)-1, p=Array.from({length:16},(_,i)=>(i.toString(2).match(/1/g)?.length??0)%2);
 const ab=A.map((a,i)=>Array.from({length:16},(_,x)=>x).filter(x=>x&&!p[a&x]));
 const V=Array.from({length:16},(_,x)=>A.reduce((s,a,i)=>s|(p[x&a]<<i),0));
 const O=A.map(a=>Array.from({length:16},(_,x)=>Array.from({length:r},(_,j)=>(a>>j&1)?x<<(r*j):0).reduce((s,b)=>s^b,0)));
 const C=new Int8Array(n), P=new Uint16Array(n);
 const goal=1+32+1024+32768;
 let visits=0,solutions=0,leaves=0,first=null;
 function look(H,used,s){
  visits++;if(H===mask){leaves++;if(s===goal){solutions++;if(!first)first=[...C];}return;}
  let best=-1, options=null;
  for(let i=0;i<n;i++)if(!(H>>i&1)){
   let ins=0;for(let j=0;j<n;j++)if((H>>j&1)&&(P[j]>>i&1))ins|=1<<j;
   let veto=ins;
   for(let j=0;j<n;j++)if((H>>j&1)&&(P[j]&ins))veto|=1<<j;
   const cs=ab[i].filter(x=>!(used>>x&1)&&!(V[x]&veto));
   if(cs.length===0)return;
   if(!options||cs.length<options.length){best=i;options=cs;if(cs.length===1)break;}
  }
  let i=best;
  for(const x of options){C[i]=x;P[i]=V[x];look(H|1<<i,used|1<<x,s^O[i][x]);}
  C[i]=0; P[i]=0;
 }
 look(0,0,0);return {n,visits,solutions,leaves,first};
}
const rest=[3,5,6,7,9,10,11,12,13,14,15];
const pc=Array.from({length:16},(_,i)=>+((i.toString(2).match(/1/g)||[]).length%2));
let stats={},visits=0,leaves=0;
for(let s=0;s<2048;s++){
 const A=[1,2,4,8,...rest.filter((_,j)=>s>>j&1)];
 if(Array.from({length:15},(_,i)=>i+1).some(c=>A.filter(a=>pc[a&c]).length<4))continue;
 const v=scan(A);stats[A.length]=(stats[A.length]??0)+1;visits+=v.visits;leaves+=v.leaves;
}
if(Object.values(stats).join()!=="1,38,338,330,165,55,11,1"||visits!==52584||leaves!==0)throw Error(JSON.stringify({stats,visits,leaves}));
{
 const n=15,steps=[1,2,4,8],A=Array.from({length:n},(_,i)=>steps.reduce((m,s)=>m|1<<((i+s)%n),0));
 for(let i=0;i<n;i++){
  let z=0;for(let j=0;j<n;j++)if(A[i]>>j&1)z^=A[j];if(z!==A[i])throw Error("idempotence");
  let f=1<<i;
  for(let k=1;k<=3;k++){
   let g=0;for(let j=0;j<n;j++)if(f>>j&1)g|=A[j];f=g;
   if(f>>i&1)throw Error("short circuit");
  }
 }
 const R=A.slice();let rank=0;
 for(let b=0;b<n;b++){
  const j=R.findIndex((x,i)=>i>=rank&&(x>>b&1));if(j<0)continue;
  [R[rank],R[j]]=[R[j],R[rank]];
  for(let i=rank+1;i<n;i++)if(R[i]>>b&1)R[i]^=R[rank];rank++;
 }
 if(rank!==8)throw Error("trace projection rank");
}
