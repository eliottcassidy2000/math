"use strict";
const assert=(x,s)=>{if(!x)throw Error(s)};
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
const det=A=>A[0][0]*A[1][1]-A[0][1]*A[1][0];
const mod=(a,m)=>(a%m+m)%m;
const A=[[1,20],[0,1]],B=[[1,0],[2,1]],P=mul(A,B),Q=mul(B,A);
assert(JSON.stringify(P)==="[[41,20],[2,1]]"&&JSON.stringify(Q)==="[[1,20],[2,41]]","ordered matrices");
assert(det(P)===1&&det(Q)===1,"det");
const trace=T=>T[0][0]+T[1][1];assert(trace(P)===42&&trace(Q)===42,"trace");
function index(rows,m){
 let k=0;
 for(let x=0;x<m;x++)for(let y=0;y<m;y++)
   if(rows.every(([a,b])=>mod(a*x+b*y,m)===0))k++;
 return m*m/k;
}
const diff=[[40,0],[0,-40]];
for(const m of [2,11,20,40,41,42,82]) {
  const d=Array.from({length:m},(_,i)=>i+1).filter(i=>m%i===0&&40%i===0).at(-1);
  assert(index(diff,m)===(m/d)**2,"diamond index");
}
assert(index([[0,20]],41)===41&&index([[2,0]],41)===41,"marginal");
assert(index([[0,20],[2,0]],41)===41**2&&index([[0,20],[0,20]],41)===41,"joint indices");
function firstLine(T,m){for(let k=1;k<=m;k++)if(T[0][0]*k%m===0)return k;}
assert(firstLine(P,41)===1&&firstLine(Q,41)===41&&firstLine(P,11)===11&&firstLine(Q,11)===11,"vertical mark");
for(const [N,q,expected] of [[220,11,[10,3,7,68,215,283]],[820,41,[10,3,7,188,755,943]]]){
 const div=Array.from({length:N-2},(_,i)=>i+2).filter(d=>N%d===0);
 const S=div.filter(d=>d%4!==0),U=[2,5,q],C=[4,20,4*q], sum=a=>a.reduce((s,x)=>s+x,0);
 assert(JSON.stringify([div.length,U.length,S.length,sum(C),sum(S),sum(div)])===JSON.stringify(expected),"divisor partition");
 assert(C.reduce((p,x,i)=>p*x/U[i],1)===32,"metric determinant");
}
console.log({trace:trace(P),P,Q,diamond41:index(diff,41),section41:[firstLine(P,41),firstLine(Q,41)],section11:[firstLine(P,11),firstLine(Q,11)]});
