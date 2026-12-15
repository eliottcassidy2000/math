const assert=require('node:assert/strict');
const mod=(x,p)=>(x%p+p)%p;
function pw(x,k,p){let a=1;while(k--)a=a*x%p;return a;}
let packets=0,checks=0;
for(const p of [5,7,11,13,17]){
 const N=p-1,A=Array.from({length:N},(_,i)=>i+1);
 function go(R,i){
   if(R.length){
     packets++;const r=R.length;
     const W=R.map(a=>mod(a*R.reduce((z,b)=>a===b?z:z*(a-b)%p,1),p));
     const M=j=>mod(R.reduce((s,a,i)=>s+W[i]*pw(a,j,p),0),p);
     let j=1;while(j<=r&&!M(j))j++;
     assert(j<=r);
     let Q=[1];
     for(const a of R){const C=Array(Q.length+1).fill(0);for(let k=0;k<Q.length;k++){C[k]=mod(C[k]-a*Q[k],p);C[k+1]=mod(C[k+1]+Q[k],p);}Q=C;}
     const end=Q.slice(1,-1).every(x=>x===0);
     assert.equal(j===r,end);
     assert.equal(j===r,W.every(x=>mod(x*x-W[0]*W[0],p)===0));
     const coeff=Array.from({length:N},(_,k)=>mod(-M(N-k),p));
     assert.equal(coeff.findLastIndex(x=>x!==0),N-j);
     for(const a of A){
       const v=mod(coeff.reduce((s,c,k)=>s+c*pw(a,k,p),0),p);
       assert.equal(v,R.includes(a)?W[R.indexOf(a)]:0);checks++;
     }
   }
   if(R.length===5)return;
   for(let k=i;k<N;k++)go([...R,A[k]],k+1);
 }
 go([],0);
}
console.log({packets,checks});