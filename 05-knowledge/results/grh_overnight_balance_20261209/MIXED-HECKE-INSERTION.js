"use strict";
const ck=(x,s)=>{if(!x)throw Error(s)};
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const mod=(a,p)=>((a%p)+p)%p;
function power(a,n,p){let b=1;for(a=mod(a,p);n;n=Math.floor(n/2),a=a*a%p)if(n%2)b=b*a%p;return b}
const f=(a,q)=>mod(a*a-3*a+3,q);
const Q=Array.from({length:17},(_,i)=>12*i+7).filter(prime);
let inversions=0;
for(const q of Q){
  const squares=[...new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q))];
  const rt=squares.filter(a=>f(a,q)===0);
  ck(rt.length===1,"unique square root of f");
  for(let e=0;e<=24;e++){
    const m=2**e,b=squares.filter(r=>power(r,m,q)===rt[0]);
    ck(b.length===1&&f(power(b[0],m,q),q)===0,"uniform dyadic marked residue");
    inversions++;
  }
}
const d=23, limit=100000, P=[];
for(let p=49;p<=limit;p+=48)if(prime(p)&&power(p,(d-1)/2,d)===d-1)P.push(p);
const active=P.filter(p=>power(2,(p-1)/3,p)!==1);
const witness=[];
for(let e=0;e<=12;e++){
  const m=2**e, vals=active.filter(p=>f(power(p,m,7),7)===0);
  ck(vals.length&&vals.every(p=>p%48===1&&p%7!==0),"actual off-progression factors");
  witness.push([e,vals.length,vals[0]]);
}
const q=31, z=Array.from({length:q-2},(_,i)=>i+2).find(a=>power(a,3,q)===1);
const I=[[1,0,0],[0,1,0],[0,0,1]], T=[[1,2,3],[5,8,13],[21,34,55]];
const trans=A=>A.map((row,i)=>row.map((_,j)=>A[j][i]));
const times=(A,B)=>A.map(row=>row.map((_,j)=>mod(row.reduce((s,x,k)=>s+x*B[k][j],0),q)));
const eq=(A,B)=>A.every((row,i)=>row.every((x,j)=>mod(x-B[i][j],q)===0));
const add=(A,B)=>A.map((row,i)=>row.map((x,j)=>mod(x+B[i][j],q)));
const scale=(A,t)=>A.map(row=>row.map(x=>mod(x*t,q)));
for(let step=0;step<3;step++){
  const H=I.map((row,i)=>row.map((_,j)=>Number(j===(i+step)%3)));
  const B=times(trans(T),times(H,T));
  let sum=scale(I,0);
  for(let j=0;j<3;j++){
    const U=I.map((row,i)=>row.map((x)=>x*power(z,i*j,q)));
    const Ui=I.map((row,i)=>row.map((x)=>x*power(z,((3-i*j%3)%3),q)));
    ck(eq(times(U,Ui),I),"phase gauges are invertible");
    const gauged=times(U,times(T,Ui));
    const gaugeAdj=times(U,times(trans(T),Ui)); // adjoint conjugates the phase
    const mixed=times(Ui,times(gaugeAdj,times(H,times(gauged,U))));
    ck(eq(mixed,scale(B,power(z,j*step,q))),"exact one-stage mixed phase");
    sum=add(sum,mixed);
  }
  ck(eq(sum,scale(B,step===0?3:0)),"sum retains only identity return");
}
console.log({inversions,primes:P.length,active:active.length,witness});
