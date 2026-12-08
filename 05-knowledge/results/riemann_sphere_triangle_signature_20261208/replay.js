'use strict';
const assert=(b,s)=>{if(!b)throw Error(s);};
const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],bar=([a,b])=>[a,-b],R=a=>[a,0];
const M=(A,B)=>A.map((r,i)=>r.map((_,j)=>add(mul(A[i][0],B[0][j]),mul(A[i][1],B[1][j]))));
const star=A=>A.map((r,i)=>r.map((_,j)=>bar(A[j][i])));
const near=(x,y)=>JSON.stringify(x.map(r=>r.map(z=>z.map(q=>Math.round(q*1e9)||0))))===JSON.stringify(y.map(r=>r.map(z=>z.map(q=>Math.round(q*1e9)||0))));
const I=[[R(1),R(0)],[R(0),R(1)]],A=[[[0,1],R(0)],[R(0),[0,-1]]];
const trace=M=>add(M[0][0],M[1][1]), assertTrace=(X,y)=>{const [a,b]=trace(X);assert(Math.abs(a-y)<1e-10&&Math.abs(b)<1e-10,'trace')};
const inv=X=>[[X[1][1],mul(R(-1),X[0][1])],[mul(R(-1),X[1][0]),X[0][0]]];
const pow=(X,n)=>{let Y=I;for(let i=0;i<n;i++)Y=M(X,Y);return Y;};
for(const n of [5,6,7,Infinity]){
 const t=2*Math.cos(Math.PI/n),c=(t*t-3)/4,a=[1/2,-t/2];
 const B=[[a,R(1)],[R(c),bar(a)]],H=[[R(-c),R(0)],[R(0),R(1)]];
 const AB=M(A,B),C=M(M(M(A,B),inv(A)),inv(B));
 assert(near(M(M(star(A),H),A),H)&&near(M(M(star(B),H),B),H),'Hermitian form');
 assert(near(M(A,inv(A)),I)&&near(M(B,inv(B)),I),'determinant');
 assertTrace(AB,t);assertTrace(C,t*t-1);
 if(n!==Infinity)assert(near(pow(AB,n),I.map(r=>r.map(z=>mul(R(-1),z)))),'product order');
 if(n===6)assert(!near(C,I),'flat commutator is not identity');
 if(n===Infinity)assert(!near(AB,I),'cusp product is not identity');
}
for(const [n,D,g] of [[5,60,0],[6,72,1],[7,168,3]]){
 let count=0;for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++)
 if(((a*d-b*c)%n+n)%n===1)count++;
 assert(count===2*D&&D*(6-n)===(2-2*g)*6*n,'principal cover');
}
const q=[];for(let x=-6;x<=6;x++)for(let y=-6;y<=6;y++)if(x*x-x*y+y*y===12)q.push([x,y]);
assert(q.length===6,'six associates of Eisenstein norm 12');
console.log('One metric family, marked parabolic limit, and three principal covers pass.');