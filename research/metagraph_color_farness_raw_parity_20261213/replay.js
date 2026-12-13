"use strict";
function verify(n,k){
 const F=Array.from({length:n},()=>new Uint8Array(n)), b=F.map(x=>x.slice());let spikes=0;
 for(let s=3;s<=Math.floor(n/2);s+=3){
  const N=n-s+1,lo=Math.ceil(N/4),hi=Math.floor(N/3);
  if(hi-lo+1<n/32)throw Error("interval support");
  let i=lo+(k*61+s*19)%(hi-lo+1)-1;
  F[i][i+s]=1;spikes++;
 }
 for(let l=2;l<=n-2;l++)for(let i=0;i+l+1<n;i++){
  let j=i+l+1, g=F[i][j]^F[i+1][j]^F[i][j-1]^F[i+1][j-1];
  b[i+1][j]=b[i][j-1]^g;
 }
 let d=0;
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){
  let f=0;for(let k=i+2;k<j;k++)f^=b[i][k];for(let k=i+1;k<j-1;k++)f^=b[k][j];
  if(f!==F[i][j])throw Error("raw inversion");
  if(i<n-1-j&&b[i][j]!==b[n-1-j][n-1-i])d++;
 }
 if(d<n*n/64)throw Error("distance");
 return [n,spikes,d];
}
console.log([96,97,128,161,192].map(n=>Array.from({length:5},(_,i)=>verify(n,i))));
