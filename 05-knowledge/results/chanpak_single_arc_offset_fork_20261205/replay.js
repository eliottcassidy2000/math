// node replay.js
const assert = require('node:assert/strict');

function edges(n){const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e}
function table(n,mask,ee=edges(n)){
 const o=new Uint32Array(n),m=1<<n;for(let k=0;k<ee.length;k++){const [i,j]=ee[k];if(mask>>k&1)o[j]|=1<<i;else o[i]|=1<<j}
 const E=new Uint32Array(m*n),F=new Uint32Array(m*n),H=new Uint32Array(m);H[0]=1;
 for(let i=0;i<n;i++){E[(1<<i)*n+i]=1;F[(1<<i)*n+i]=1}
 for(let u=1;u<m;u++)for(let i=0;i<n;i++)if(u>>i&1){
 const e=E[u*n+i],f=F[u*n+i];H[u]+=e;
 for(let j=0;j<n;j++)if(!(u>>j&1)){let k=(u|1<<j)*n+j;if(o[i]>>j&1) E[k]+=e;else F[k]+=f}
 }
 return {E,F,H}
}
function basic(n){
 const ee=edges(n), H=Array.from({length:1<<ee.length},(_,i)=>table(n,i,ee).H.at(-1)),out={};
 for(let i=0;i<ee.length;i++)for(let j=i+1;j<ee.length;j++){
 const d=+!ee[i].some(x=>ee[j].includes(x)),res=out[d]??={min:0,max:0,pure:[],freq:{}};
 for(let m=0;m<H.length;m++)if(!(m>>i&1)&&!(m>>j&1)){
 let v=[H[m],H[m^1<<i],H[m^1<<j],H[m^1<<i^1<<j]],q=v[3]-v[2]-v[1]+v[0];res.max=Math.max(res.max,q);res.min=Math.min(res.min,q);res.freq[q]=(res.freq[q]??0)+1;
 if(q&&res.pure.length<8&&
    (v[0]===v[1]&&v[0]===v[2]||v[3]===v[1]&&v[3]===v[2]||v[0]===v[1]&&v[1]===v[3]||v[0]===v[2]&&v[2]===v[3]))res.pure.push([m,ee[i],ee[j],v,q]);
 }}
 return out;
}
function profile(n,mask,ee=edges(n)){
 const {E,F,H}=table(n,mask,ee),r=(1<<n)-1,B=Array(n).fill(0),C=Array(n).fill(0),G=Array.from({length:n},()=>Array(n).fill(0));
 for(let u=1;u<=r;u++){const v=r^u;for(let i=0;i<n;i++)if(E[u*n+i]){
 B[i]+=E[u*n+i]*H[v];
 if(v)for(let j=0;j<n;j++)G[i][j]+=E[u*n+i]*F[v*n+j];
 }}
 for(let u=1;u<=r;u++){const v=r^u;for(let i=0;i<n;i++)if(F[u*n+i])C[i]+=F[u*n+i]*H[v]}
 const h=x=>{let c=0;for(let i=0;i<n;i++)if(x>>i&1){c+=F[r*n+i];for(let j=0;j<n;j++)if(!(x>>j&1))c+=G[j][i]}else c+=E[r*n+i];return c}
 return {B,C,G,h,a:H[r]}
}
function find(n,bound){
 const ee=edges(n),out=[];
 for(let m=0;m<bound;m++){
 const {a,B,h}=profile(n,m,ee);
 const bb=x=>B.reduce((p,c,i)=>p+((x>>i&1)?c:0),0);
 const list=Array.from({length:1<<n},(_,i)=>bb(i));
 for(let x=0;x<=list.length-1;x++){
 const dif=[];for(let p=1;p<list.length;p++)if(list[x^p]===list[x])dif.push(p);
 for(let i=0;i<dif.length;i++)for(let j=i+1;j<dif.length;j++){
 const p=dif[i],q=dif[j];if(p&q)continue;
 const v=[h(x),h(x^p),h(x^q),h(x^p^q)];
 if(v[0]===v[1]&&v[0]===v[2]&&v[0]!==v[3]){out.push({m,a,B,b:bb(((1<<n)-1)^x),x,p,q,v});if(out.length===12)return out}
 }
 }
 }return out
}

function detailed(n,m,x){let p=profile(n,m),{E,F,H}=table(n,m),K=(1<<n)-1;
let B=0,C=0,e=0,f=0;for(let j=0;j<n;j++)if(x>>j&1){C+=p.C[j];f+=F[K*n+j]}else{B+=p.B[j];e+=E[K*n+j]}
return {a:p.a,B,C,E:e,F:f,W:p.B.reduce((a,b)=>a+b,p.a),h:p.h(x)};
}

function census(n) {
 const ee=edges(n),K=1<<ee.length;
 const ps=Array.from({length:K},(_,m)=>profile(n,m,ee));
 const b=(p,x)=>p.B.reduce((s,t,i)=>s+(x>>i&1?0:t),0);
 let matched=0,pure={};
 for(let m=0;m<K;m++)for(let j=0;j<ee.length;j++)if(!(m>>j&1)){
  const a=ps[m],q=ps[m|1<<j];if(a.a!==q.a)continue;
  for(let x=0;x<(1<<n);x++){
   const B=b(a,x);if(B!==b(q,x))continue;matched++;
   const dh=Math.abs(a.h(x)-q.h(x));if(dh){
    const k=[a.a,B,dh].join('/');pure[k]=(pure[k]||0)+1;
   }
  }
 }
 return {matched,pure};
}
assert.deepEqual(census(4),{matched:432,pure:{}});
assert.deepEqual(census(5),{matched:12160,pure:{'9/41/2':120,'9/66/6':120,'9/9/2':120}});
function board(w,revs) {
 const n=w.length,ee=edges(n),K=1<<n,N=n+1;
 const rv=new Set(revs.map(x=>x.join()));
 const A=(i,j)=>i!==j&&(i===n?+w[j]:j===n?1-w[i]:(i<j)!==rv.has([Math.min(i,j),Math.max(i,j)].join()));
 const dp=new Uint32Array(2*K*N),H=new Uint32Array(2*K);H[0]=1;
 for(let i=0;i<N;i++)dp[(1<<i)*N+i]=1;
 for(let v=1;v<2*K;v++)for(let i=0;i<N;i++)if(dp[v*N+i]){
  let t=dp[v*N+i];H[v]+=t;
  for(let j=0;j<N;j++)if(!(v>>j&1)&&A(i,j))dp[(v|1<<j)*N+j]+=t;
 }
 let B=0;for(let v=1;v<K;v++)for(let i=0;i<n;i++)if(w[i]==='0')B+=dp[v*N+i]*H[(K-1)^v];
 return [H[K-1],B,H[2*K-1]];
}
assert.deepEqual(board('011010000110',[[5,7],[5,9]]),[9,7185,2981]);
assert.deepEqual(board('101101010010',[[7,9],[7,11]]),[9,5986,4253]);
assert.deepEqual(board('101101010010',[[7,11]]),[9,5986,4255]);
function count(i,k,l,t){
 let z=i?290115n:161175n,M=(1n<<t)-1n,L=t+8n,X=1n<<k,Y=1n<<l;
 const u=M*(i?189n:105n),r=M*(i?195n:234n),fz=i?-220655n:-147119n,fu=(i?-36855n:-24570n)*(1n<<(t-8n))+(i?291n:195n);
 return (i?5995n:7194n)*(z*(1n<<L)*X*Y+u*Y)+9n*(-z*r*X+fz+fu-2n)+(i?4253n:2981n);
}
assert.equal(count(0,1n,1n,9n),607562107886027n);
assert.equal(count(1,1n,1n,9n),911343161829029n);
for(let k=1n;k<=8n;k++)for(let l=1n;l<=8n;l++)for(let t=9n;t<=19n;t++)assert.equal(2n*count(1,k,l,t)-3n*count(0,k,l,t),-23n);
console.log('All small-core cases and the exact single-arc fork replayed.');
