'use strict';
const check=(x,m)=>{if(!x)throw Error(m)};
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
const ind=(n,S)=>Array.from({length:n},(_,i)=>BigInt(S.includes(i)));
function conv(a,b){const n=a.length;return a.map((_,d)=>a.reduce((v,x,u)=>v+x*b[(d-u+n)%n],0n));}
function power(a,k){let b=ind(a.length,[0]);while(k){if(k&1)b=conv(a,b);a=conv(a,a);k>>=1;}return b;}
function skew(n,w){const k=(n-1)/2;return Array.from({length:k},(_,i)=>w>>i&1?i+1:n-i-1);}
function pathCount(n,S){
 let dp=new Int32Array((1<<n)*n);dp[n]=1;
 for(let m=1;m<1<<n;m+=2)for(let i=0;i<n;i++)if(dp[m*n+i])for(const a of S){
  const j=(i+a)%n;if(!(m>>j&1))dp[(m|1<<j)*n+j]+=dp[m*n+i];
 }
 return n*dp.slice(-n).reduce((a,b)=>a+b,0);
}
const S=[1,3,6,7,9],T=[1,6,7,8,9];
for(const a of [S,T])check(eq(power(ind(11,a),2).map(x=>+(x!==0n)),[0,...Array(10).fill(1)]),'same Boolean square');
check(pathCount(11,S)===93467&&pathCount(11,T)===92411,'Hamiltonian path counts');
for(const n of [5,7,9,11,13,15]){
 let k=(n-1)/2;
 for(let w=0;w<1<<k;w++){
  let S=skew(n,w),a=ind(n,S),q=conv(a,a),par=Array(n).fill(0n);
  for(const s of S)par[2*s%n]=1n;
  check(eq(q.map(x=>x%2n),par),'parity doubles');
  const miss=[];
  for(let d=1;d<n;d++)if(S.every(x=>!a[(x+d)%n]))miss.push(d);
  if(miss.length){check(miss.length===2,'missing only one opposite pair');for(const d of miss)check(conv(a,ind(n,[0,d])).filter(x=>x===1n).length===n-1,'unique glue');}
 }
}
for(const p of [3,5,7]){
 for(const k of [2,p,2*p,p+1]){
  const seen=new Map();
  for(let m=1;m<(1<<p)-1;m++){
   const S=Array.from({length:p},(_,i)=>i).filter(i=>m>>i&1),a=ind(p,S);
   const v=power(a,k).join(),same=seen.get(v);
   const translate=Array.from({length:p},(_,d)=>d).filter(d=>k*d%p===0);
   if(same)check(translate.some(d=>eq(a,ind(p,same.map(x=>(x+d)%p)))),'prime-power collisions');
   else seen.set(v,S);
  }
 }
}
for(const [p,k] of [[3,3],[5,2]]){
 const n=p**k,R=Array.from({length:(p-1)/2},(_,i)=>i+1);
 let mark=null;
 for(let w=0;w<1<<k;w++){
  const a=Array(n).fill(0n);
  for(let d=1;d<n;d++){let x=d,j=0;while(x%p===0){x/=p;j++}let y=x%p;if(w>>j&1)y=p-y;a[d]=BigInt(R.includes(y));}
  const b=a.map((_,i)=>a[(n-i)%n]),v=conv(a,b).join();
  if(mark===null)mark=v;else check(mark===v,'layer reversals preserve marked Gram');
 }
}
for(let n=3;n<=5;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 for(let w=0;w<1<<edges.length;w++){
  const a=Array.from({length:n},()=>Array(n).fill(0));
  edges.forEach(([i,j],t)=>{a[i][j]=w>>t&1;a[j][i]=1-a[i][j];});
  const q=a.map((r,i)=>r.map((_,j)=>r.reduce((v,x,t)=>v+x*a[t][j],0)));
  const m=q.map((r,i)=>r.map((v,j)=>v-q[j][i]));
  const d=m.map(r=>(n-1)/2+r.reduce((a,b)=>a+b,0)/(n-2));
  check(a.every((r,i)=>r.every((v,j)=>i===j||v===(1+d[i]-d[j]-m[i][j])/2)),'integer square decoder');
 }
}
console.log('Checked exact squaring, parity squaring, the Boolean counterexample, prime-power recovery and labeled layer flips.');
