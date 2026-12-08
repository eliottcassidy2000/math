"use strict";
const ck=(b,m)=>{if(!b)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i),M=x=>(x%11+11)%11;
const mul=([a,b,c,d],[u,v,w,z])=>[M(a*u+b*w),M(a*v+b*z),M(c*u+d*w),M(c*v+d*z)];
const I=[1,0,0,1],id=x=>x.join()===I.join();
function pow(A,n){let B=I;for(;n;n>>=1,A=mul(A,A))if(n&1)B=mul(B,A);return B;}
function order(A){let j=1;while(!id(pow(A,j)))j++;return j;}
const pts=R(11).flatMap(x=>R(11).map(y=>[x,y]));
const lines=[...R(11).map(x=>[x,1]),[1,0]];
const map=(A,[x,y])=>[M(A[0]*x+A[1]*y),M(A[2]*x+A[3]*y)];
const fixedLine=(A,[x,y])=>{const [a,b]=map(A,[x,y]);return M(a*y-b*x)===0;};
function ret(p){let n=1;for(const x of R(p))for(const y of R(p))if((y*y+y-x*x*x+x*x+10*x+20)%p===0)n++;return n;}
function balances(N,orders){const x=orders.filter(k=>k!==1&&k!==N),sq=v=>{for(let p=2;p*p<=v;p++)if(v%(p*p)===0)return false;return true},pr=v=>{for(let p=2;p*p<=v;p++)if(v%p===0)return false;return v>1};return [x.length,x.filter(sq).length,x.filter(pr).length];}
for(const p of [23,89]){
 const n=ret(p),a=p+1-n,A=[0,M(-p),1,M(a)],m=order(A),N=121*m;
 ck(m===(p===23?3:10),"Frobenius orders");
 const rows=[],S=new Set();
 for(const s of R(m+1).slice(1))if(m%s===0){
  const B=pow(A,m/s),f=lines.filter(l=>fixedLine(B,l)).length,d0=s===1?1:121,d1=f*(s===1?1:11);
  S.add(s);if(f)S.add(11*s);S.add(121*s);
  if(s>1)ck(pts.filter(x=>map(B,x).join()===x.join()).length===1,"fixed-free");
  rows.push({s,f,subgroupCounts:[d0,d1,1]});
 }
 const b=balances(N,[...S]);ck(b.join()===(p===23?"3,2,2":"10,7,3"),"order balance");
 const proj=R(m+1).slice(1).find(j=>lines.every(l=>fixedLine(pow(A,j),l)));
 ck(proj===(p===23?3:5),"projective orders");
 console.log({p,n,trace:a,A,m,N,proj,orders:[...S].sort((a,b)=>a-b),balance:b,rows});
}
