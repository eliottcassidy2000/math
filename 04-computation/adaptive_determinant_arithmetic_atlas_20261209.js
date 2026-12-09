'use strict';
const a=require('node:assert/strict');
const mod=(x,m)=>(x%m+m)%m;
const det=(v,w)=>v[0]*w[1]-v[1]*w[0];
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
const vp=(x,p)=>{if(!x)return Infinity;let d=0;while(x%p===0){x/=p;d++;}return d;};
for(const p of [2,3,5])for(const r of [1,2,3]){
 const N=p**r,v=[1,1];
 for(const checks of [[[1,1+p],1],[[1,1+p**2],Math.min(2,r)],[[0,1],r]]){
  const [w,s]=checks,e=Math.max(0,s-vp(det(v,w),p));let count=0,prim=0;
  for(let x=0;x<N;x++)for(let y=0;y<N;y++)if(!mod(det(v,[x,y]),N)&&!mod(det(w,[x,y]),p**s)){count++;if(x%p||y%p)prim++;}
  a.equal(count,p**(r-e));a.equal(prim>0,e===0);
 }
}
const x=[9,25],y=[16,25];
a.equal(vp(det(x,y),7),1);a.equal(vp(det(x,y),5),2);
for(let H=3;H<=80;H++){
 const x=[1,H],y=[H-2,H-1],M=H*H-3*H+1;
 a.equal(gcd(...x),1);a.equal(gcd(...y),1);a.equal(Math.abs(det(x,y)),M);
}
const H=18,w=[7,13],u=[1,2],M=6;
a.equal(det(w,u),1);
const rivals=[];
for(let d=1;d<=H;d++)for(let n=0;n<=d;n++)if(gcd(n,d)===1&&mod(det(w,[n,d]),M)===0)rivals.push(n+'/'+d);
const lattice=[];
for(let k=-Math.ceil(H*13/M);k<=Math.ceil(H*13/M);k++)for(let h=-100;h<=100;h++)if(gcd(h,k*M)===1){const [n,d]=[h*w[0]+k*M*u[0],h*w[1]+k*M*u[1]];if(d>0&&d<=H&&n>=0&&n<=d)lattice.push(n+'/'+d);}
a.deepEqual(rivals.sort(),lattice.sort());
console.log('Same-place rank test, adaptive depths, sharp height scale, and exact rivals: PASS');
