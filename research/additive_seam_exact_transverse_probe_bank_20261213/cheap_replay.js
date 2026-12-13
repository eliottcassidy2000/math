'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
const C=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n-i+1)/i;return a;};
const wt=x=>x.toString(2).replaceAll('0','').length;
const remainders=[0,14,28,42,55,69,83];
for(let m=1;m<=300;m++){
 const a=Math.floor(m/7),r=m%7;
 assert(96*a+remainders[r]===Math.ceil(96*m/7),'phase remainder '+m);
}
for(let k=3;k<=11;k+=2){
 const N=1<<k,S=N-1,m=(k-1)/2,removed=new Uint8Array(N);
 for(let x=0;x<N;x++)if(wt(x)<=m&&(wt(x)&1)!==(m&1))removed[x]=removed[x^S]=1;
 let e=0,lows=0;
 for(let x=0;x<N;x++){
  let d=0;
  for(let i=0;i<k;i++){
   const y=x^(1<<i);
   assert(!(removed[x]&&removed[y]),'adjacent low vertices');
   d++;if(x<y)e++;
  }
  if(!removed[x]){d++;if(x<(x^S))e++;}
  else lows++;
  assert(d===k+1-removed[x],'local basis/circuit');
 }
 assert(lows/2===2**(k-2)-C(k-1,m)/2,'induced matching size');
 assert(e===N*(2*k+1)/4+N*C(k-1,m)/2**(k+1),'odd-dimension count');
 console.log({k,N,deletedEdges:lows/2,probes:e});
}
