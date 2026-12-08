'use strict';

function mat(n,m){const A=Array.from({length:n},()=>Array(n).fill(0));for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=m>>k&1;A[j][i]=1-A[i][j]}return A}
function H(A){const n=A.length,N=1<<n,d=Array.from({length:N},()=>Array(n).fill(0));for(let i=0;i<n;i++)d[1<<i][i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(s>>j&1&&A[j][i])d[s][i]+=d[s^(1<<i)][j];return d[N-1].reduce((a,b)=>a+b,0)}
function apex(A,m){return [...A.map((r,i)=>[...r,1-(m>>i&1)]),[...A.map((_,i)=>m>>i&1),0]]}
function join(A,B){return [...A.map(r=>[...r,...B.map(()=>1)]),...B.map(r=>[...A.map(()=>0),...r])]}
function square(n){const E=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>j!==i&&Number.isInteger(Math.sqrt(i+j+2))));let found=[];function go(P,u){if(P.length===n){if(P[0]<P[n-1])found.push(P.map(x=>x+1));return}for(const i of E[P[P.length-1]])if(!u.has(i)){u.add(i);go([...P,i],u);u.delete(i);}}for(let i=0;i<n;i++)go([i],new Set([i]));return found}

const a=require('node:assert/strict');
const T=mat(4,4),C=mat(3,5),U=apex(T,6);
a.deepEqual([H(T),H(U),H(join(T,C)),H(join(U,C))],[5,11,15,33]);
for(const B of [join(T,C),join(C,T)])for(let u=0;u<128;u++)a.equal(H(apex(B,u))===31,false);
const T15=mat(5,40);a.deepEqual([H(T15),H(apex(T15,2)),H(mat(6,88))],[15,31,33]);
const vs=(n,p)=>{let k=0;while(n%p===0n){k++;n/=p;}return k};
let t=[2n,-1n];
for(let k=2;k<=120;k++)t.push(-t[k-1]-3n*t[k-2]);
for(let k=1;k<=120;k++){
 const n=3n**BigInt(k)+1n-t[k];
 a.equal(vs(n,3n),k%2?0:1+vs(BigInt(k/2),3n));
 a.equal(vs(n,5n),(k%4?1:2)*(1+vs(BigInt(k),5n)));
 a.equal(vs(n,11n),k%5?0:1+2*vs(BigInt(k/5),11n));
}
a.deepEqual([1,2,3,4,5,10].map(k=>Number(3n**BigInt(k)+1n-t[k])),[5,15,20,75,275,58575]);
const aliquot=n=>Array.from({length:n-1},(_,i)=>i+1).filter(i=>n%i===0).reduce((x,y)=>x+y,0);
for(const c of [[33,15,9,4,3,1],[735,633,215,49,8,7,1]])for(let i=0;i<c.length-1;i++)a.equal(aliquot(c[i]),c[i+1]);
for(let k=2;k<15;k++)a.equal(square(k).length,0);
a.equal(square(15).length,1); a.equal(square(33).length,669);
console.log('Verified the marked tournament square, Frobenius valuations, aliquot break and square-sum controls.');
