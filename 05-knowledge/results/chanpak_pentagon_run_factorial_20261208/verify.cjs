'use strict';

const C=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<=(n-1)/2)));
const TT=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
function M(n,mask){let A=TT(n);for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=mask>>k&1;A[j][i]=1-A[i][j];}return A}
function H(A){let n=A.length,N=1<<n,d=new Float64Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(m>>i&1){const s=m^(1<<i);for(let j=0;j<n;j++)if(s>>j&1&&A[j][i])d[m*n+i]+=d[s*n+j];}
 return d.subarray((N-1)*n).reduce((a,b)=>a+b,0);}
const ap=(A,u)=>[...A.map((r,i)=>[...r,1-(u>>i&1)]),[...A.map((_,i)=>u>>i&1),0]];

const a=require('node:assert/strict');
function sub(Q,children){const v=[];children.forEach((A,k)=>A.forEach((_,j)=>v.push([k,j])));
 return v.map(([r,i])=>v.map(([s,j])=>r===s?children[r][i][j]:Q[r][s]));}
const join=(A,B)=>sub(TT(2),[A,B]);
function coeffs(Q,K){
 const n=Q.length-1,all=(1<<n)-1, memo=new Map();
 function go(used,last,r){
  if(r>K)return Array(K+1).fill(0);
  const key=[used,last,r].join(',');
  if(memo.has(key))return memo.get(key);
  let R=Array(K+1).fill(0);if(used===all&&r>0)R[r]=1;
  for(let u=0;u<=n;u++){
   if(u>0&&(used>>(u-1)&1))continue;
   if(last>=0&&!Q[last][u])continue;
   const y=go(u===0?used:used|(1<<(u-1)),u,r+ +(u===0));
   R=R.map((a,i)=>a+y[i]);
  }
  memo.set(key,R);return R;
 }
 return go(0,-1,0);
}
function reader(r){
 const K=r-1,Q=TT(2*K+1);
 for(let i=0;i<K;i++){
   Q[0][r+i]=0;Q[r+i][0]=1;
   for(let j=0;j<K;j++){Q[1+i][r+j]=+(i<=j);Q[r+j][1+i]=+(i>j);}
 }
 return Q;
}
const fac=n=>n===0?1:n*fac(n-1);
for(let r=1;r<=5;r++){
 const Q=reader(r), A=coeffs(Q,r);
 a.equal(A[r],fac(r-1));for(let j=1;j<=r;j++)a.equal(A[j]%fac(j-1),0);
}
const core=M(4,4);
a.deepEqual([H(core),H(ap(core,2)),H(ap(core,6))],[5,9,11]);
for(const [n,mask,h] of [[1,0,1],[5,41,13],[5,40,15],[6,280,41],[6,344,43]])a.equal(H(M(n,mask)),h);
for(let m=0;m<=7;m++){
 const T=join(C(3),TT(m));a.equal(H(sub(C(3),[T,TT(1),TT(1)])),3+12*2**m);
}
console.log('Verified the sharp run factorials, named +2 switch, binary seeds, and the Fermat ray.');
