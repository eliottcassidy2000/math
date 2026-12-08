'use strict';
const a=require('node:assert/strict');
const C=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<=(n-1)/2)));
const TT=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));
function lex(A,B){const n=A.length,m=B.length;return Array.from({length:n*m},(_,i)=>Array.from({length:n*m},(_,j)=>{
 const u=Math.floor(i/m),v=Math.floor(j/m);return u===v?B[i%m][j%m]:A[u][v];}));}
function H(A){const n=A.length,N=1<<n,d=new Float64Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(m>>i&1){const s=m^(1<<i);for(let j=0;j<n;j++)if(s>>j&1&&A[j][i])d[m*n+i]+=d[s*n+j];}
 return d.subarray((N-1)*n).reduce((a,b)=>a+b,0);}
function P(s,k){return k+(s-2)*k*(k-1)/2;}
function constructibleOdd(n){
 for(const p of [3,5,17,257,65537])if(n%p===0)n/=p;
 return n===1;
}
function scan(s){const res=[],K=s===3?5:s===4?1:s%2?10*s-28:3*(s-2)/2-3;for(let k=1;k<=K;k++)if(P(s,k)%2&&constructibleOdd(P(s,k)))res.push([k,P(s,k)]);return res;}
a.deepEqual([3,5,7,9,11,13,15,17,21,27,33].map(scan),
 [[[1,1],[2,3],[5,15]],[[1,1],[2,5],[6,51]],[[1,1]],[[1,1]],[[1,1]],[[1,1]],[[1,1],[2,15]],[[1,1],[2,17]],[[1,1]],[[1,1],[5,255]],[[1,1]]]);
const round=[C(15),lex(C(3),C(5)),lex(C(5),C(3)),lex(C(5),TT(3))].map(H);
a.deepEqual([4,6,8].map(scan),[[[1,1]],[[1,1],[3,15]],[[1,1]]]);
a.deepEqual(round,[198464295,193215375,197030475,173103045]);
a.equal(round[1]%375,0);a.equal(round[2]%1215,0);
console.log('15-vertex Hamiltonian counts',round);
console.log('Verified odd constructible polygonal layers and tournament controls.');
