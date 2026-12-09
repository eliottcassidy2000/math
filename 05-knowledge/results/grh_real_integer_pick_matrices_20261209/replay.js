"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const D=a=>a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
const A=[[300,290,120],[290,285,145],[120,145,75]];
const minors=[[0,1],[0,2],[1,2]].map(([i,j])=>A[i][i]*A[j][j]-A[i][j]**2);
assert(minors.every(t=>t>0)&&D(A)<0,'pair tests are insufficient');
const ps=[];for(let n=2;n<=10000;n++)if(ps.every(p=>p*p>n||n%p))ps.push(n);
function psi(x){let e=0;while(x<20){e-=1/x;x++}const y=1/(x*x);return e+Math.log(x)-.5/x-y/12+y*y/120-y*y*y/252+y**4/240}
function order(p,q){let x=p%q,s=1;while(x!==1){x=x*(p%q)%q;s++}return s}
function G(q,s){const d=q===1?1:q-1,r1=q===1?1:0,r2=(d-r1)/2;
 let g=1/s+1/(s-1)+(q===1?0:(q-2)*Math.log(q)/2)+r1*(psi(s/2)-Math.log(Math.PI))/2+r2*(psi(s)-Math.log(2*Math.PI));
 for(const p of ps){
   const f=q===1||p===q?1:order(p,q),a=p===q?1:d;const y=Math.exp(f*s*Math.log(p));if(y!==Infinity)g-=a*Math.log(p)/(y-1);
 }return g}
const S=[10,20,40,80,160,320],cert=[];
for(const q of [1,3,5,7,11,13,23]){
 const g=S.map(s=>G(q,s));const L=S.map((_,i)=>S.map((_,j)=>(g[i]+g[j])/(S[i]+S[j]-1))),pivots=[];
 for(let j=0;j<S.length;j++){
  pivots.push(L[j][j]);assert(L[j][j]>0,'numerical positive pivot');
  for(let a=j+1;a<S.length;a++)for(let b=j+1;b<S.length;b++)L[a][b]-=L[a][j]*L[j][b]/L[j][j];
 }cert.push([q,Math.min(...pivots)]);
}
console.log(JSON.stringify({scaledCounterexample:{minors,det:D(A)},sampleMinPivots:cert}));
