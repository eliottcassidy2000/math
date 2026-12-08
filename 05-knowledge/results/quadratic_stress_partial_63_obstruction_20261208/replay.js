'use strict';
const assert=require('node:assert/strict');
function H(w){const n=w.length,N=1<<n,dp=new Float64Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(dp[m*n+i])for(let j=0;j<n;j++)if(!(m>>j&1)&&((i<j)===(w[i]===w[j]))) dp[(m|1<<j)*n+j]+=dp[m*n+i];let h=0;for(let i=0;i<n;i++)h+=dp[(N-1)*n+i];return h;}
const G=x=>(x*x-29)/4;
const B=[7,5,3,1,-1,-3,-5,-7],S=B.map(G);
assert.deepEqual(S,[5,-1,-5,-7,-7,-5,-1,5]);
assert.deepEqual([...new Set(B.map(G))].sort((a,b)=>a-b),[-7,-5,-1,5]);
assert.deepEqual([...new Set(B.map(x=>G(G(x))))].sort((a,b)=>a-b),[-7,-1,5]);
assert.equal(H(S.map(x=>Math.sign(x))),65);
const pts=[[10,5],[8,6],[5,5],[0,5],[-5,5],[-8,6],[-10,5]];
assert(pts.slice(1).every(([x,y],j)=>pts[j][0]*y-x*pts[j][1]>0));
const amp=pts.map(([x,y])=>2*(x*x+y*y)/25-3);
assert.deepEqual(amp,[7,5,1,-1,1,5,7]);
assert.equal(H(amp.map(Math.sign)),51);
assert.deepEqual(amp.map((_,i)=>H(amp.filter((_,j)=>i!==j).map(Math.sign))),[23,23,23,1,23,23,23]);
const spec=[];
for(let n=1;n<=8;n++){
 const seen=new Set();for(let m=0;m<1<<(n-1);m++)seen.add(H(Array.from({length:n},(_,i)=>m>>i&1)));
 for(const t of [7,21,63])assert(!seen.has(t));
 spec.push([...seen].sort((a,b)=>a-b));
}
assert.deepEqual(spec[6],[1,33,47,51,105,123,137,151,175]);assert.equal(spec[7][1],65);
console.log('Exact orbit, both isothermal configurations and all small angular words verified.');
