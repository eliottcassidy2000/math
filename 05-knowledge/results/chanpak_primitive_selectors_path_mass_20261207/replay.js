'use strict';
const assert=require('node:assert/strict');
function H(rows){let n=rows.length,N=1<<n,dp=new Int32Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let m=1;m<N;m++){let p=m*n;for(let i=0;i<n;i++)if(dp[p+i]){let j=rows[i]&~m;while(j){let z=j&-j;dp[(m|z)*n+31-Math.clz32(z)]+=dp[p+i];j-=z;}}}let h=0;for(let i=0;i<n;i++)h+=dp[(N-1)*n+i];return h;}
function ext(base,mask){let n=base.length,z=[...base,mask];for(let i=0;i<n;i++)if(!(mask>>i&1))z[i]|=1<<n;return z;}
function* T(n){if(n===1){yield [0];return;}for(const a of T(n-1))for(let i=0;i<1<<(n-1);i++)yield ext(a,i);}
function* next(base,N){for(let i=0;i<1<<base.length;i++){let z=ext(base,i);if(H(z)===N)yield z;}}
function canon(r){const n=r.length,out=r.map(x=>x.toString(2).replace(/0/g,'').length);const keys=out.map((a,i)=>a*1000000 + out.reduce((acc,v,j)=>acc+((r[i]>>j)&1? 7**v :0),0));const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>keys[i]-keys[j]);let best=Infinity;function go(l){if(l===n){let code=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) code=2*code+((r[order[i]]>>order[j])&1);if(code<best)best=code;return;}for(let k=l;k<n&&keys[order[k]]===keys[order[l]];k++){[order[k],order[l]]=[order[l],order[k]];go(l+1);[order[k],order[l]]=[order[l],order[k]];}}go(0);return best;}
function restrict(r,ids){return ids.map(x=>ids.reduce((s,y,j)=>s+(((r[x]>>y)&1)<<j),0))}
function strong(r){let seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=r[i];if(seen!==((1<<r.length)-1))return false;let t=r.map((_,i)=>r.reduce((a,b,j)=>a+(((b>>i)&1)<<j),0));seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=t[i];return seen===((1<<r.length)-1);}
function idsOf(n,z){return [...Array(n).keys()].filter(i=>z>>i&1);}
function aut(t){let p=[...Array(t.length).keys()],count=0,n=p.length;function f(j){if(j===n){count++;return;}for(let k=j;k<n;k++){[p[k],p[j]]=[p[j],p[k]];if(p.slice(0,j).every((u,i)=>(t[u]>>p[j]&1)===(t[i]>>j&1)))f(j+1);[p[k],p[j]]=[p[j],p[k]];}}f(0);return count;}

function allExtensions(r) {
 const n=r.length,N=1<<n,full=N-1;
 const total=new Int32Array(N);total[0]=1;
 const dp=new Int32Array(N*n);
 for(let a=0;a<n;a++)dp[(1<<a)*n+a]=1;
 for(let m=1;m<N;m++)for(let u=0;u<n;u++){
   const v=dp[m*n+u];if(!v)continue;total[m]+=v;
   let bits=r[u]&~m;
   while(bits){const bit=bits&-bits;dp[(m|bit)*n+31-Math.clz32(bit)]+=v;bits-=bit;}
 }
 const even=new Uint8Array(N);even[0]=1;
 for(let m=1;m<N;m++)even[m]=1-even[m&(m-1)];
 const W=Array.from({length:n},()=>new Int32Array(n));
 for(let a=0;a<n;a++){
  dp.fill(0);dp[(1<<a)*n+a]=1;
  for(let m=1<<a;m<N;m++)for(let u=0;u<n;u++){
   const v=dp[m*n+u];if(!v)continue;
   if(even[m])W[a][u]+=v*total[full^m];
   let bits=r[u]&~m;
   while(bits){const bit=bits&-bits;dp[(m|bit)*n+31-Math.clz32(bit)]+=v;bits-=bit;}
  }
 }
 const hout=Int32Array.from(W,row=>row.reduce((s,x)=>s+x,0));
 const cuts=new Int32Array(N);
 for(let mask=1;mask<N;mask++){
   const first=mask&-mask,a=31-Math.clz32(first),prev=mask^first;
   let b=prev, s=cuts[prev]+hout[a];
   while(b){const bit=b&-b,j=31-Math.clz32(bit); s-=W[a][j]+W[j][a];b-=bit;}
   cuts[mask]=s;
 }
 return Array.from(cuts,c=>total[full]+2*c);
}

const watched=[3,5,13,19,29,35,57,91,113], ans={};
let reps=[[0]], widths=[];
for(let n=2;n<=9;n++){
 const nx=new Map;
 for(const a of reps){const hs=allExtensions(a);for(let z=0;z<hs.length;z++){
   const h=hs[z]; if(h>113)continue; const r=ext(a,z);
   let c=canon(r);if(!nx.has(c))nx.set(c,r);
 }}
 reps=[...nx.values()];widths.push(reps.length);
 for(const x of reps){
  const h=H(x);if(!watched.includes(h)||!strong(x))continue;
  const a=aut(x);ans[h]??={};ans[h][n]??={};ans[h][n][a]=(ans[h][n][a]||0)+1;
 }
}
assert.deepEqual(widths,[1,2,4,12,56,359,884,1561]);
assert.deepEqual(ans,{
 3:{3:{3:1}},5:{4:{1:1}},13:{5:{1:1}},19:{6:{1:2}},
 29:{6:{1:4},7:{1:2}},35:{7:{1:2}},
 57:{7:{1:2,3:2},8:{1:3}},91:{7:{1:15},8:{1:12},9:{1:2}},
 113:{7:{1:4},8:{1:8},9:{1:2}},
});
for(const r of T(5))assert.deepEqual(allExtensions(r),Array.from({length:32},(_,k)=>H(ext(r,k))));
const fact=[1];
for(let i=1;i<=10;i++)fact[i]=fact[i-1]*i;
const choose=(n,k)=>fact[n]/fact[k]/fact[n-k];
for(let n=3;n<=6;n++){
 let sum=0, sum2=0, N=0;
 for(const r of T(n)){let h=H(r);sum+=h;sum2+=h*h;N++;}
 const mu=fact[n]/2**(n-1);
 assert.equal(sum,N*mu);
 let expected=0;
 for(let k=2;k<n;k+=2)for(let c=1;c<=k/2&&c+k<=n;c++)
  expected+=2**c*fact[n-k]**2/(fact[n]*fact[n-k-c]*fact[c])*choose(k/2-1,c-1);
 assert.ok(Math.abs(sum2/(N*mu**2)-1-expected)<1e-12);
}
function wordH(s){let a=0n,h=1n,b=0n;for(const c of s){let x=BigInt(c);if(!x)h+=a+b;a=2n*a+x;b=x;}return h;}
function num(s,rev=false){return BigInt('0b'+(rev?[...s].reverse().join(''):s));}
let middleTests=0;
for(let a=2;a<=8;a++){
 const L=4*a+2,b=3*a+2;
 const w=Array.from({length:L},(_,i)=>[0,a,b].includes(i)?'1':'0').join('');
 const c=2*a+1, s=w.slice(0,c)+'1'+w.slice(c+1);
 assert.equal(wordH(s)-wordH(w),-(1n<<BigInt(a+1)));
 for(let k=1;k<=4;k++)for(let i=a+1;i+k<=b;i++)for(let v=1;v<2**k;v++){
   let V=v.toString(2).padStart(k,'0'), W=w.slice(0,i)+V+w.slice(i+k);
   let A=num(V),D=num(V,true),X=A<<BigInt(L-i-k),Y=D<<BigInt(i-1);
   let short=wordH(V)-1n-A;
   if(i===a+1&&V[0]==='1')short--;
   if(i+k<b&&V[k-1]==='1')short++;
   const delta=X-Y-((X+Y)>>BigInt(a))+short;
   assert.equal(wordH(W)-wordH(w),delta);
   const edits=Array.from({length:k},(_,j)=>i+j).filter((_,j)=>V[j]==='1');
   assert.equal(X===Y,edits.every(e=>edits.includes(L-e)));
   middleTests++;
 }
}
console.log({widths,ans,varianceOrders:[3,4,5,6],middleTests});
