"use strict";
const assert=require("node:assert/strict");
function board(n,T){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n-1;i++)for(let j=i;j<n-1;j++)A[i][j+1]=T[i][j],A[j+1][i]=1-T[i][j];
 return A;
}
function H(A){
 const n=A.length,N=1<<n,P=new Uint32Array(N*n);
 for(let i=0;i<n;i++)P[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(P[s*n+i])
  for(let j=0;j<n;j++)if(!(s&(1<<j))&&A[i][j])P[(s|1<<j)*n+j]+=P[s*n+i];
 return P.slice((N-1)*n).reduce((s,a)=>s+a,0);
}
function deriv(A,indices){
 const n=A.length,d=indices.length;let ans=0;
 for(let mask=0;mask<1<<d;mask++){
   let flips=0;
   for(let j=0;j<d;j++){const i=indices[j],b=+(!!(mask&(1<<j)));A[i][i+1]=b;A[i+1][i]=1-b;flips+=1-b;}
   ans+=(flips%2?-1:1)*H(A);
 }
 return ans;
}
for(let n=3;n<=8;n++){
 for(let test=0;test<16;test++){
  const r=n-1,T=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>((i+2)*(j+3)*(test+11)^((i+5*test)<<(j%3)))&1));
  const A=board(n,T);
  const shift=Array.from({length:r},(_,i)=>A[i].slice(1));
  for(let i=0;i<r;i++)for(let j=0;j<i;j++)
   assert.equal(shift[i][j],i===j+1?0:1-shift[j+1][i-1]);
  const all=Array.from({length:r},(_,i)=>i);
  assert.equal(deriv(A,all),n%2?2:0);
  if(n%2===0)for(let k=0;k<r;k++)assert.equal(deriv(A,all.filter(i=>i!==k)),k%2?0:(k===0||k===r-1?2:4));
 }
 if(n%2===0){
  const q=n-3,a=n-2,b=n-1,A=board(n,Array.from({length:n-1},()=>Array(n-1).fill(1)));
  for(const [i,j] of [[a,0],[b,0],[q,a],[q,b],[a,b]]){A[i][j]=1;A[j][i]=0;}
  const S=Array.from({length:n-3},(_,i)=>i);
  assert.equal(deriv(A,S),4);
  assert.equal(deriv(board(n,Array.from({length:n-1},()=>Array(n-1).fill(1))),S),0);
 }
}
console.log("Verified shifted lower-triangle law, top interactions, and sharpness witnesses.");

const mul=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((v,x,k)=>v+x*B[k][j],0)));
for(let n=1;n<=8;n++){
 const M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(i*7+j*3+1)%11));
 const N=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(i*3+j*4+2)%13));
 const len=3*n+2,p=n,q=2*n+1,A=Array.from({length:len},()=>Array(len).fill(0));
 for(let i=0;i<len;i++)for(let j=i+1;j<len;j++){
  let x=1; // Includes X->p->Y->q->Z for the marked path.
  if(i<p&&j>p&&j<q)x=M[i][j-p-1];
  if(i>p&&i<q&&j>q)x=N[i-p-1][j-q-1];
  if((i<p&&j>=q)||(i===p&&j>q))x=0;
  A[i][j]=x;A[j][i]=1-x;
 }
 for(let i=0;i<len-1;i++)assert.equal(A[i][i+1],1);
 const R=mul(A,A),D=mul(M,N);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)assert.equal(R[i][q+1+j],D[i][j]);
 const r=len-1,C=A.slice(0,r).map(x=>x.slice(1));
 const S=Array.from({length:r},(_,i)=>Array.from({length:r},(_,j)=>+(j===i+1)));
 const L=mul(mul(C,S),C);
 for(let i=0;i<r;i++)for(let j=0;j<r;j++)assert.equal(L[i][j]+A[i][0]*A[0][j+1]+A[i][r]*A[r][j+1],R[i][j+1]);
}
console.log("Verified products with a pinned diagonal and the shifted middle glue.");
