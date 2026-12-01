"use strict";
const assert=require("node:assert/strict");
const m=56,t=Array.from({length:55},(_,i)=>i).filter(j=>j!==31);
const shifts=t=>[0,t,(2*t+Number(t>=28))%m];
const mod=(x,m)=>(x%m+m)%m;
const miss={};
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
 const d=new Set(t.map(k=>mod(shifts(k)[j]-shifts(k)[i],m)));
 assert.equal(d.size,54);
 miss[""+i+j]=Array.from({length:m},(_,x)=>x).filter(x=>!d.has(x));
}
assert.deepEqual(miss,{"01":[31,55],"02":[7,55],"12":[28,32]});
const w=x=>mod(x,8)===0?1:mod(x,8)===4?-1:0;
const X=Array.from({length:3},(_,i)=>Array.from({length:m},(_,x)=>i===0?w(x):-w(x-1)));
const norm=X.flat().reduce((s,x)=>s+x*x,0);let energy=0;
for(const k of t)for(let b=0;b<m;b++){
 const a=shifts(k);let v=0;
 for(let i=0;i<3;i++)v+=X[i][mod(b-a[i],m)];
 energy+=v*v;
}
assert.equal(norm,42);assert.equal(energy,2380);assert.equal(225*norm-4*energy,-70);
function det(A,p){
 A=A.map(r=>r.map(x=>mod(x,p))); let r=1;
 for(let i=0;i<A.length;i++){
  let u=i;while(u<A.length&&!A[u][i])u++;if(u===A.length)return 0;
  if(u!==i){[A[u],A[i]]=[A[i],A[u]];r=mod(-r,p);}
  r=r*A[i][i]%p;let v=1;while(v*A[i][i]%p!==1)v++;
  for(let j=i+1;j<A.length;j++)if(A[j][i]){
   const f=A[j][i]*v%p;
   for(let k=i+1;k<A.length;k++)A[j][k]=mod(A[j][k]-f*A[i][k],p);
  }
 }
 return r;
}
const F=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>{
 const a=Array(m).fill(0);
 for(const k of t){const z=shifts(k);a[mod(z[j]-z[i],m)]++;}
 return a;
}));
const G=Array.from({length:165},(_,a)=>Array.from({length:165},(_,b)=>{
 const i=Math.floor(a/55),j=Math.floor(b/55),x=a%55,y=b%55;
 return 225*Number(a===b)-4*(F[i][j][mod(x-y,m)]-F[i][j][mod(x-55,m)]);
}));
for(let p of [3,5,11,13,17,19,23,29,31,37,41]){
 const a=det(G,p); assert(Array.from({length:p},(_,j)=>j*j%p).includes(a));
 console.log({p,det:a});
}
assert.equal(3192*56/2-3192-(57*56/2-57),84645);
console.log({norm,energy,violates:225*norm-4*energy});

const J=t.filter(k=>![7,39,47].includes(k)), out=Array.from({length:J.length},()=>Array(m).fill(0));
let contacts=0;
for(let a=0;a<J.length;a++){
 const shift=shifts(J[a]);
 for(let i=0;i<3;i++)for(let x=0;x<m;x++){
  const v=(i===0?2:1)*X[i][x];if(v===0)continue;
  contacts++;out[a][mod(x+shift[i],m)]+=v;
 }
}
const e=out.flat().reduce((s,x)=>s+x*x,0);
assert.equal(J.length,51);assert.equal(contacts,2142);
assert.equal(e,4732);assert.equal(225*84-4*e,-28);
console.log({sparseContacts:contacts,sparseEnergy:e,negativeCertificate:225*84-4*e});
const rec=(a,k)=>{a=BigInt(a);let x=2n,y=a;for(let j=2;j<=k;j++)[x,y]=[y,a*y-55n*x];return k===0?x:y;};
const want=["53089344","2389839760","108643550400","5231822127840","255851469941760"];
for(let k=1;k<=9;k++){
 const trace=(k%2===0?172368n:0n)+rec(56,k)+56n*rec(-1,k)+1672n*rec(7,k)+1463n*rec(-8,k);
 assert.equal(trace%BigInt(2*k),0n);
 if(k<=4)assert.equal(trace,0n);else assert.equal(String(trace/BigInt(2*k)),want[k-5]);
}
