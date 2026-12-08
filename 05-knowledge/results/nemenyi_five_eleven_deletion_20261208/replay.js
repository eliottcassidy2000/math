'use strict';
const assert=require('node:assert/strict');
function score(xs,lambda){
  const n=xs.length,N=1<<n,D=Array.from({length:N},()=>Array(n).fill(0));
  const s=xs.map(x=>Math.sign(lambda(x)));
  assert(s.every(Boolean));
  for(let j=0;j<n;j++)D[1<<j][j]=1;
  for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(D[m][i])
    for(let j=0;j<n;j++)if(!(m>>j&1)&&(xs[i]-xs[j])*s[i]*s[j]>0)
      D[m|1<<j][j]+=D[m][i];
  return D[N-1].reduce((a,b)=>a+b,0);
}
const xs=[2,1,0,-1,-2], lambda=x=>2*x*x-1;
assert.deepEqual(xs.map(lambda),[7,1,-1,1,7]);
assert.equal(score(xs,lambda),11);
assert.deepEqual(xs.map((_,i)=>score(xs.filter((_,j)=>i!==j),lambda)),[5,5,1,5,5]);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
  const xs=Array.from({length:a+b+1},(_,j)=>a-j);
  assert.equal(score(xs,lambda),2+(2**a-1)*(2**b-1));
}
console.log('One physical five-site stress, four 5-path cards, and all sampled one-negative formulas verified.');
