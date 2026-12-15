'use strict';
const assert = require('node:assert/strict');
const smith = (A,p,K)=>{const m=p**K,mod=a=>((a%m)+m)%m, v=a=>{if(!a)return K;let k=0;while(a%p===0){k++;a/=p;}return k;}, inv=a=>{let t=0,u=1,r=m,s=a;while(s){const q=Math.floor(r/s);[t,u]=[u,t-q*u];[r,s]=[s,r-q*s];}if(r!==1)throw Error(a);return mod(t);};A=A.map(r=>r.map(mod));const out=[];for(let i=0;i<A.length;i++){let k=K,r=i,c=i;for(let a=i;a<A.length;a++)for(let b=i;b<A.length;b++)if(v(A[a][b])<k){k=v(A[a][b]);r=a;c=b;}if(k===K){out.push(...Array(A.length-i).fill(K));break;}out.push(k);[A[i],A[r]]=[A[r],A[i]];for(const row of A)[row[i],row[c]]=[row[c],row[i]];const d=p**k, s=inv(A[i][i]/d);A[i]=A[i].map(x=>mod(s*x));for(let a=i+1;a<A.length;a++){const q=A[a][i]/d;for(let b=i;b<A.length;b++)A[a][b]=mod(A[a][b]-q*A[i][b]);}}return out;};
const darts=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)if(a!==b)darts.push([a,b]);
for(let w=3;w<100;w+=2){
  const A=darts.map(([a,b],i)=>darts.map(([x,y],j)=>Number(i===j)*w+Number(b===x&&a!==y)));
  const v2=x=>{let k=0;while(x%2===0){x/=2;k++;}return k;};
  const expected=[...Array(4).fill(v2(w*w-1)),v2(w+1)+1,v2(w*w-1)+v2(w+3)-1].map(x=>Math.min(x,10)).sort((a,b)=>a-b);
  assert.deepEqual(smith(A,2,10).filter(Boolean),expected);
}
let fork=0, edges=new Set();
for(const [a,b] of darts) for(let c=0;c<5;c++) if(c!==a&&c!==b){
  const first=[a,b].sort().join(''), other=[0,1,2,3,4].filter(x=>x!==a&&x!==b&&x!==c).join('');
  edges.add([first,other].sort().join('|'));fork++;
}
assert.equal(fork,60);assert.equal(edges.size,15);
console.log('48 integral stencils and 60 marked forks checked');
