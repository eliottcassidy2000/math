'use strict';

const mod=(a,p)=>(a%p+p)%p;
const inv=(a,p)=>Array.from({length:p-1},(_,i)=>i+1).find(i=>mod(i*a,p)===1);
function record(T,p){
 const w=T.map(t=>inv(T.filter(v=>v!==t).reduce((z,v)=>mod(z*(t-v),p),1),p));
 const coeff=T.map(t=>{const row=[1];for(let j=1;j<p;j++)row.push(mod(row[j-1]*(-t-j+1)*inv(j,p),p));return row;});
 const A=Array.from({length:p},(_,k)=>mod(2*T.reduce((s,t,i)=>s+w[i]*coeff[i][k],0),p));
 if(A[0]||A[1]||A[2]!==1)throw Error(JSON.stringify({T,p,w,A}));
 return A;
}
const out=[];
for(const p of [5,7,11,13,17]){
 const N=p-1,T=[];
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)T.push(record([i,j,k],p));
 let distinct=0;const hist={};
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){
  const A=T[i],B=T[j],r=A.findIndex((v,k)=>v!==B[k]);
  if(r<3||r+1>=p)throw Error(JSON.stringify({p,r,A,B}));
  let first=-1,c=0;for(let z=0;z<p;z++){
   let s=0;for(let k=0;k<=z;k++)s+=(k+1)*((B[k+1]||0)*A[z-k]-(A[k+1]||0)*B[z-k]);
   s=mod(s,p);if(s){first=z;c=s;break;}
  }
  if(first!==r+1||c!==mod((r-2)*(B[r]-A[r]),p))throw Error(JSON.stringify({p,r,first,c,A,B}));
  hist[first]=(hist[first]||0)+1;distinct++;
 }
 out.push({p,distinct,hist});
}
const N=42,p=7,powers=[1];for(let i=1;i<N;i++)powers.push(powers[i-1]*3%p);
const phase=powers.flatMap((v,i)=>v===(1+5*i)%p?[i]:[]),cut={};
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++){
 const type=[phase.filter(x=>x>i&&x<=j).length,phase.filter(x=>x>j&&x<=k).length,phase.filter(x=>x<=i||x>k).length].sort().join('');
 cut[type]=(cut[type]||0)+1;
}
const result={out,phase,cut};

console.log(JSON.stringify(result,null,2));
