'use strict';
{

const M=15,good=t=>t%3!==0&&t%5!==0,mod=x=>(x%15+15)%15,P=Array.from({length:225},(_,k)=>k).filter(k=>good(k%15));
function solve(r,N){
 const out=[],alive=[];
 for(let m=0;m<15;m++){
  const add=(t,z)=>mod(t+2*(m+r*z)),L=add(1,0),L2=add(L,0);if(!good(L)||!good(L2))continue;
  let A=Array(225).fill(0n),B=Array(225).fill(0n);A[L2]=1n;for(let k of P)if(good(add(k%15,k/15|0)))B[k]=1n;
  let seq=[],sa=[],sb=[],cross=[],support=[];
  for(let q=0;q<=N;q++){
   let j=0n,c=0,d=0,C=[];
   for(let k of P){if(A[k])c++;if(B[k])d++;if(A[k]&&B[k]){j+=A[k]*B[k];C.push(k)}}
   seq.push(j);sa.push(c);sb.push(d);cross.push(C.length);support.push([A.map(String),B.map(String)]);
   let h=(q+1)%15,F=Array(225).fill(0n),G=Array(225).fill(0n);
   for(let k of P)for(let s of [-h,h]){let t=k%15,z=k/15|0;
    if(A[k]){let x=mod(z+s),u=add(t,x);if(good(u))F[15*x+u]+=A[k]}
    if(B[k]){let u=mod(t-2*(m+r*z));if(good(u))G[15*mod(z+s)+u]+=B[k]}
   }
   A=F;B=G;
  }
  out.push({m,seq:seq.map(String),sa,sb,cross,support});
 }
 return out;
}


function tern(r){
 const mod=x=>(x%3+3)%3,A0=Array(9).fill(0n),B0=Array(9).fill(0n),data=[];
 A0[1]=1n;for(let z=0;z<3;z++)for(let t=1;t<3;t++)if(mod(t+2*r*z))B0[3*z+t]=1n;
 let A=A0,B=B0;
 for(let q=0;q<=6;q++){
  data.push([A,B,A.reduce((s,x,i)=>s+x*B[i],0n)]);
  let F=Array(9).fill(0n),G=Array(9).fill(0n),h=(q+1)%3;
  for(let z=0;z<3;z++)for(let t=1;t<3;t++)for(let d of [-h,h]){let x=mod(z+d),u=mod(t+2*r*x),v=mod(t-2*r*z);if(u)F[3*x+u]+=A[3*z+t];if(v)G[3*x+v]+=B[3*z+t];}
  A=F;B=G;
 }return data
}
const prop=(a,b,m)=>a.every((x,j)=>m*BigInt(x)===BigInt(b[j]));
for(const r of [4,11]){
 const L=solve(r,90),a=L.find(x=>x.m===0), banned=[1,2,5,9,12,13,16,17,20,24,27,28];
 for(const x of L)if(x.m!==0&&x.sa[60])throw Error("late translation");
 for(let t=0;t<2;t++)if(!prop(a.support[60][t],a.support[90][t],4n))throw Error("unit eigenstate");
 for(let q=60;q<90;q++)if(BigInt(a.seq[q])!==(banned.includes(q%30)?0n:4n**BigInt(q/15|0)))throw Error("unit count");
}
for(const r of [1,2]){
 const v=tern(r);
 for(const i of [0,1])if(!prop(v[0][i],v[6][i],4n))throw Error("ternary eigenstate");
 for(let q=0;q<6;q++)if(v[q][2]!==2n**BigInt(Math.floor(2*q/3)))throw Error("ternary base");
}

}
{

const p=5,states=[];for(let w=0;w<p;w++)for(let t=1;t<p;t++)states.push([w,t]);
const mod=x=>(x%p+p)%p,id=(w,t)=>t?4*w+t-1:-1,K=20;
const make=h=>Array.from({length:K},(_,k)=>{const row=Array(K).fill(0n),[z,t]=states[k];for(let x of [-h,h]){let w=mod(z+x),u=mod(t+2*w),a=id(w,u);if(a>=0)row[a]++}return row});
const I=Array.from({length:K},(_,i)=>Array.from({length:K},(_,j)=>BigInt(i===j)));
const mul=(a,b)=>a.map(row=>Array.from({length:K},(_,j)=>row.reduce((s,v,i)=>s+v*b[i][j],0n)));
function char(a){let tr=[0n],z=I,c=[1n];for(let n=1;n<=K;n++){z=mul(z,a);tr.push(z.reduce((s,r,i)=>s+r[i],0n));c.push(-Array.from({length:n},(_,i)=>c[i]*tr[n-i]).reduce((s,v)=>s+v,0n)/BigInt(n));}return c.map(String)}
function comps(P){let a=P.map((r,i)=>r.map((w,j)=>Boolean(w||i===j)));for(let k=0;k<K;k++)for(let i=0;i<K;i++)for(let j=0;j<K;j++)if(a[i][k]&&a[k][j])a[i][j]=true;let got=new Set(),o=[];for(let i=0;i<K;i++)if(!got.has(i)){let C=[];for(let j=0;j<K;j++)if(a[i][j]&&a[j][i]){got.add(j);C.push(j)}o.push(C)}return o}
const P=[1,2,3,4,0].map(make).reduce(mul,I),Q=[0,4,3,2,1].map(make).reduce(mul,I);

const Cp=comps(P)[0], Cq=comps(Q)[0];
const b=states.map(([w,t])=>mod(t+2*w)!==0);
const reach=(a,i,targets)=>{let S=new Set([i]);for(let n=0;n<K;n++)for(let x of [...S])a[x].forEach((z,y)=>{if(z)S.add(y)});return [...S].some(y=>targets.includes(y))};
let miss=[];
for(let r=1;r<p;r++)for(let m of [0,3,4]){
 const inv=Array.from({length:p},(_,i)=>i).find(i=>r*i%p===1),x=id(mod(m*inv),mod((1+4*m)*inv));
 if(!reach(P,x,Cp))miss.push([r,m,"forward"]);
}
if(!Cq.some(i=>reach(Q,i,b.flatMap((v,j)=>v?[j]:[]))))miss.push("backward");
let bridges=[];for(let h=0;h<5;h++){
 const list=Array.from({length:h},(_,i)=>i+1);
 const J=[...list,...list.reverse()].map(make).reduce(mul,I);
 let a=Cp.flatMap(i=>Cq.filter(j=>J[i][j]>0n).map(j=>[i,j]));bridges.push(a[0]??null)
}
const want=["1","-32","380","-2128","5792","-5376","-10304","38400","-59904","65536","-59392","45056","-20480"];for(const A of [P,Q]){const p=char(A),C=comps(A);if(p.slice(0,13).join()!==want.join()||p.slice(13).some(x=>x!=="0")||C[0].length!==12||!C[0].some(i=>A[i][i]>0n)||C.slice(1).some(x=>x.length!==1||A[x[0]][x[0]]!==0n))throw Error("Perron block");}if(miss.length||bridges.some(x=>!x))throw Error("bridge");console.log({unitBlock:"16 per 30",ternaryBlock:"16 per 6",bridges,characteristic:char(P)});
}
