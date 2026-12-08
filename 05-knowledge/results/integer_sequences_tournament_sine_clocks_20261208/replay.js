"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m)},mod=(a,n)=>(a%n+n)%n;
function circ(n,K){const D=new Set(K);return R(n).map(i=>R(n).map(j=>i===j?0:D.has(mod(j-i,n))?1:-1));}
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
const tr=A=>A.reduce((s,r,i)=>s+r[i],0);
const amp=(n,K,j)=>2*K.reduce((s,k)=>s+Math.sin(2*Math.PI*j*k/n),0);
const Q=[1,2,4],C=[1,2,3];
const lift=K=>R(49).filter(k=>k&&(k%7?K.includes(k%7):Q.includes(k/7)));
const A=lift(Q),B=lift(C);
ck(R(49).filter(j=>j%7).every(j=>Math.abs(amp(49,A,j)-amp(49,B,j))<1e-10),"primitive alias");
const tr4=(n,S)=>{const X=mul(circ(n,S),circ(n,S));return tr(mul(X,X));};
const t4=[tr4(49,A),tr4(49,B)];
ck(t4[0]!==t4[1],"full spectra distinguish");
const D=[1,3,4,5,9],P=circ(11,D),P2=mul(P,P);
ck(P2.every((r,i)=>r.every((v,j)=>v===(i===j?-10:1))),"Paley11 square");
for(const n of [7,9,11,13]){
 const m=(n-1)/2,sign=R(m).map(k=>k%3===2?-1:1);
 const q=R(m).map(j=>2*sign.reduce((w,s,k)=>w+s*Math.sin(2*Math.PI*(j+1)*(k+1)/n),0));
 ck(sign.every((s,k)=>Math.abs(s-2/n*q.reduce((w,z,j)=>w+z*Math.sin(2*Math.PI*(j+1)*(k+1)/n),0))<1e-12),"sine inversion");
}
const seq=[2,-1,3],M=3,L=7,m=7;
function liftMatrix(b){return R(m*L).map(i=>R(m*L).map(j=>{
 if(i===j)return 0;
 let a=Math.floor(i/L),c=Math.floor(j/L),s=i%L,t=j%L,d=mod(c-a,m);
 if(d===0)return mod(t-s,L)<=M?1:-1;
 if(d<=M)return mod(t-s,L)<M+b[d-1]?1:-1;
 return mod(s-t,L)<M+b[m-d-1]?-1:1;
}));}
const q=liftMatrix(seq),z=liftMatrix([0,0,0]);
for(let i=0;i<m*L;i++)for(let b=0;b<m;b++){
 const d=mod(b-Math.floor(i/L),m);
 ck(R(L).reduce((s,k)=>s+q[i][b*L+k]-z[i][b*L+k],0)===(d===0?0:d<=M?2*seq[d-1]:-2*seq[m-d-1]),"unweighted integer lift");
}
console.log({Paley11SignedTrace:[-110,1210,-13310],composite49FourthTraces:t4,integerLiftOrder:m*L});
